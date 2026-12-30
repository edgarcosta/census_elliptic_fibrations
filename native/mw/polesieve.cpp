#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>
#include "search.hpp"
#include "binary.hpp"
namespace census::mw {
namespace {
using U = std::uint64_t;
__extension__ typedef unsigned __int128 W;
using f2::degree;
using f2::gcd;
using f2::mul;
using f2::rem;
static inline int degW(W x) {
    U hi = (U)(x >> 64);
    return hi ? 64 + degree(hi) : degree((U)x);
}
static W mulW(W a, W b) {
    W r = 0;
    while (b) {
        if (b & 1)
            r ^= a;
        a <<= 1;
        b >>= 1;
    }
    return r;
}
static U rev(U a, int n) {
    U r = 0;
    for (int i = 0; i <= n; ++i)
        if ((a >> i) & 1)
            r |= U(1) << (n - i);
    return r;
}
static U trunc(U a, int k) {
    return k >= 64 ? a : a & ((U(1) << k) - 1);
}
struct Place {
    U h;
    int d;
    std::vector<U> xs;
    unsigned char red[6][256];
    unsigned reduce(U f) const {
        return red[0][f & 255] ^ red[1][(f >> 8) & 255] ^ red[2][(f >> 16) & 255] ^ red[3][(f >> 24) & 255] ^
               red[4][(f >> 32) & 255] ^ red[5][(f >> 40) & 255];
    }
};
static std::vector<Place> tables(const std::array<U, 5> &a) {
    std::vector<Place> ps;
    for (int d = 1; d <= 6; ++d)
        for (U h = U(1) << d; h < (U(1) << (d + 1)); ++h) {
            bool irr = true;
            for (int e = 1; e <= d / 2 && irr; ++e)
                for (U f = U(1) << e; f < (U(1) << (e + 1)); ++f)
                    if (rem(h, f) == 0) {
                        irr = false;
                        break;
                    }
            if (!irr)
                continue;
            Place p;
            p.h = h;
            p.d = d;
            U b1 = rem(a[0], h), b3 = rem(a[2], h), b4 = rem(a[3], h), b6 = rem(a[4], h);
            for (U x = 0; x < (U(1) << d); ++x) {
                U x2 = rem(mul(x, x), h), L = rem(mul(b1, x), h) ^ b3,
                  R = rem(mul(x2, x) ^ mul(b4, x) ^ b6, h);
                for (U y = 0; y < (U(1) << d); ++y)
                    if (rem(mul(y, y) ^ mul(L, y), h) == R) {
                        p.xs.push_back(x);
                        break;
                    }
            }
            for (int j = 0; j < 6; ++j)
                for (int c = 0; c < 256; ++c)
                    p.red[j][c] = (unsigned char)rem(U(c) << (8 * j), h);
            ps.push_back(p);
        }
    return ps;
}
typedef std::tuple<U, U, U> Sec;
static void emit(const std::array<U, 5> &a, U A, U B, int b, std::set<Sec> &out) {
    if (gcd(A, B) != 1)
        return;
    W B2 = mulW(B, B), B3 = mulW(B2, B), A2 = mulW(A, A);
    W R = mulW(A2, A) ^ mulW(a[3], mulW(A, mulW(B2, B2))) ^ mulW(a[4], mulW(B3, B3));
    W L = mulW(a[0], mulW(A, B)) ^ mulW(a[2], B3);
    int m = 7 + 3 * b;
    U C = 0;
    if (!L) {
        for (int j = 0; j < 128; ++j)
            if ((R >> j) & 1) {
                if (j % 2 || j / 2 >= m)
                    return;
                C |= U(1) << (j / 2);
            }
        out.insert(Sec(A, B, C));
        return;
    }
    std::array<W, 128> basis{};
    std::array<U, 128> sol{};
    for (int j = 0; j < m; ++j) {
        W v = (W(1) << (2 * j)) ^ (L << j);
        U s = U(1) << j;
        while (v) {
            int k = degW(v);
            if (!basis[k]) {
                basis[k] = v;
                sol[k] = s;
                break;
            }
            v ^= basis[k];
            s ^= sol[k];
        }
    }
    W v = R;
    while (v) {
        int k = degW(v);
        if (!basis[k])
            return;
        v ^= basis[k];
        C ^= sol[k];
    }
    out.insert(Sec(A, B, C));
    out.insert(Sec(A, B, C ^ (U)L));
}
}
void polesieve(const std::array<U, 5> &codes, int b, std::vector<Section> &result) {
    const U a1 = codes[0];
    if (codes[1] != 0)
        throw std::invalid_argument("pole sieve requires a2 = 0");
    auto ps = tables(codes);
    std::set<Sec> out;
    U a1r = rev(a1, 2);
    for (int d = 0; d <= b; ++d)
        for (U B = U(1) << d; B < (U(1) << (d + 1)); ++B) {
            U B2 = mul(B, B);
            std::vector<int> act;
            std::vector<U> mask(ps.size(), 0);
            bool skip = false;
            for (unsigned i = 0; i < ps.size(); ++i) {
                auto &p = ps[i];
                U g = rem(B2, p.h);
                if (!g)
                    continue;
                for (U x : p.xs)
                    mask[i] |= U(1) << rem(mul(x, g), p.h);
                if (!mask[i]) {
                    skip = true;
                    break;
                }
                act.push_back(i);
            }
            if (skip)
                continue;
            U aB = mul(a1, B);
            std::vector<U> T(d);
            for (int j = 0; j < d; ++j)
                T[j] = (U(1) << (2 * j)) ^ rem(aB << j, B2);
            U Br = rev(B, d), aBr = mul(a1r, Br);
            for (int m = 0; m + d <= b; ++m) {
                std::vector<U> tops;
                if (m == 0)
                    tops.push_back(0);
                else {
                    int k = 2 * m;
                    U Br2 = trunc(mul(Br, Br), k), inv = 1;
                    for (int i = 1; i < k; ++i)
                        if ((trunc(mul(Br2, inv), k) >> i) & 1)
                            inv |= U(1) << i;
                    for (U u = 1; u < (U(1) << m); u += 2) {
                        U V = trunc(mul(u, u) ^ (trunc(mul(aBr, u), m) << m), k), Qt = trunc(mul(V, inv), k),
                          Q = 0;
                        for (int i = 0; i < k; ++i)
                            if ((Qt >> i) & 1)
                                Q |= U(1) << (4 + 2 * m - i);
                        tops.push_back(Q);
                    }
                }
                for (U Qb : tops) {
                    U A = mul(B2, Qb);
                    for (U g = 0;;) {
                        for (unsigned q = 0;;) {
                            bool ok = true;
                            for (int i : act) {
                                if (!((mask[i] >> ps[i].reduce(A)) & 1)) {
                                    ok = false;
                                    break;
                                }
                            }
                            if (ok) {
                                emit(codes, A, B, b, out);
                            }
                            if (++q == 32) {
                                A ^= B2 << 4;
                                break;
                            }
                            A ^= B2 << __builtin_ctz(q);
                        }
                        if (++g == (U(1) << d))
                            break;
                        A ^= T[__builtin_ctzll(g)];
                    }
                }
            }
        }
    for (const auto &section : out)
        result.push_back({std::get<0>(section), std::get<1>(section), std::get<2>(section)});
}
}
