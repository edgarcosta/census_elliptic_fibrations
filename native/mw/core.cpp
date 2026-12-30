#include "core.hpp"
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
namespace census::mw {
namespace {
struct RationalMatrix {
    fmpq_mat_t value;
    RationalMatrix(int rows, int cols) { fmpq_mat_init(value, rows, cols); }
    explicit RationalMatrix(const Matrix &a)
        : RationalMatrix(a.size(), a.empty() ? 0 : a[0].size()) {
        for (int i = 0; i < fmpq_mat_nrows(value); ++i)
            for (int j = 0; j < fmpq_mat_ncols(value); ++j)
                fmpq_set_mpq(fmpq_mat_entry(value, i, j), a[i][j].get_mpq_t());
    }
    RationalMatrix(const RationalMatrix &) = delete;
    RationalMatrix &operator=(const RationalMatrix &) = delete;
    ~RationalMatrix() { fmpq_mat_clear(value); }
    Q entry(int i, int j) const {
        Q x;
        fmpq_get_mpq(x.get_mpq_t(), fmpq_mat_entry(value, i, j));
        return x;
    }
};
}
Q determinant(const Matrix &a) {
    RationalMatrix m(a), d(1, 1);
    fmpq_mat_det(fmpq_mat_entry(d.value, 0, 0), m.value);
    return d.entry(0, 0);
}
std::vector<Q> solve(const Matrix &a, const std::vector<Q> &b) {
    int n = a.size();
    RationalMatrix m(a), rhs(n, 1), solution(n, 1);
    for (int i = 0; i < n; ++i)
        fmpq_set_mpq(fmpq_mat_entry(rhs.value, i, 0), b[i].get_mpq_t());
    if (!fmpq_mat_solve(solution.value, m.value, rhs.value))
        throw std::runtime_error("singular height matrix");
    std::vector<Q> out;
    for (int i = 0; i < n; ++i)
        out.push_back(solution.entry(i, 0));
    return out;
}
static Matrix product(const Matrix &c, const Matrix &g) {
    int m = c.size(), n = g.size();
    RationalMatrix change(c), gram(g), transpose(n, m), tmp(m, n), result(m, m);
    fmpq_mat_transpose(transpose.value, change.value);
    fmpq_mat_mul(tmp.value, change.value, gram.value);
    fmpq_mat_mul(result.value, tmp.value, transpose.value);
    Matrix out(m, std::vector<Q>(m));
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j)
            out[i][j] = result.entry(i, j);
    return out;
}
Lattice build(const Curve &e, const std::vector<Point> &pts) {
    Lattice out;
    std::vector<Q> h;
    std::vector<int> idx(pts.size());
    std::iota(idx.begin(), idx.end(), 0);
    for (const auto &p : pts)
        h.push_back(e.height(p));
    std::stable_sort(idx.begin(), idx.end(), [&](int i, int j) { return h[i] < h[j]; });
    for (int i : idx) {
        if (h[i] == 0)
            continue;
        int r = out.basis.size();
        std::vector<Q> v;
        for (const auto &p : out.basis)
            v.push_back(e.pairing(pts[i], p));
        auto c = solve(out.gram, v);
        Q residual = h[i];
        for (int j = 0; j < r; ++j)
            residual -= v[j] * c[j];
        if (residual != 0) {
            if (residual < 0)
                throw std::runtime_error("negative residual");
            for (int j = 0; j < r; ++j)
                out.gram[j].push_back(v[j]);
            v.push_back(h[i]);
            out.gram.push_back(v);
            out.basis.push_back(pts[i]);
            continue;
        }
        Z den = 1;
        for (const auto &x : c)
            mpz_lcm(den.get_mpz_t(), den.get_mpz_t(), x.get_den_mpz_t());
        if (den == 1)
            continue;
        fmpz_mat_t a, u, hnf;
        fmpz_mat_init(a, r + 1, r);
        fmpz_mat_init(u, r + 1, r + 1);
        fmpz_mat_init(hnf, r + 1, r);
        for (int j = 0; j < r; ++j) {
            fmpz_set_mpz(fmpz_mat_entry(a, j, j), den.get_mpz_t());
            Q scaled = c[j] * den;
            fmpz_set_mpz(fmpz_mat_entry(a, r, j), scaled.get_num_mpz_t());
        }
        fmpz_mat_hnf_transform(hnf, u, a);
        auto gens = out.basis;
        gens.push_back(pts[i]);
        std::vector<Point> nb;
        Matrix cm(r, std::vector<Q>(r));
        for (int j = 0; j < r; ++j) {
            Point p;
            for (int k = 0; k <= r; ++k) {
                Z z;
                fmpz_get_mpz(z.get_mpz_t(), fmpz_mat_entry(u, j, k));
                if (z != 0)
                    p = e.add(p, e.mul(gens[k], z));
            }
            nb.push_back(p);
            for (int k = 0; k < r; ++k) {
                Z z;
                fmpz_get_mpz(z.get_mpz_t(), fmpz_mat_entry(hnf, j, k));
                cm[j][k] = Q(z) / den;
            }
        }
        out.basis = nb;
        out.gram = product(cm, out.gram);
        fmpz_mat_clear(a);
        fmpz_mat_clear(u);
        fmpz_mat_clear(hnf);
    }
    return out;
}
Q covering_bound(const Matrix &g) {
    if (g.empty())
        return 0;
    int n = g.size();
    RationalMatrix gram(g);
    fmpz_mat_t reduced;
    fmpz_mat_init(reduced, n, n);
    fmpz_t scale, minor;
    fmpz_init(scale);
    fmpz_init(minor);
    fmpq_mat_get_fmpz_mat_matwise(reduced, scale, gram.value);
    fmpz_lll_t context;
    fmpz_lll_context_init(context, 0.75, 0.51, GRAM, EXACT);
    fmpz_lll(reduced, nullptr, context);
    Q sum = 0;
    Z current, previous = 1, denominator;
    // Successive leading Gram determinants have ratio equal to the squared orthogonal norm.
    for (int i = 1; i <= n; ++i) {
        fmpz_mat_t prefix;
        fmpz_mat_window_init(prefix, reduced, 0, 0, i, i);
        fmpz_mat_det(minor, prefix);
        fmpz_mat_window_clear(prefix);
        fmpz_get_mpz(current.get_mpz_t(), minor);
        sum += Q(current) / previous;
        previous = current;
    }
    fmpz_get_mpz(denominator.get_mpz_t(), scale);
    fmpz_clear(minor);
    fmpz_clear(scale);
    fmpz_mat_clear(reduced);
    return sum / (4 * denominator);
}
}
