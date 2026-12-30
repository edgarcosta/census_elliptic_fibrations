#include "core.hpp"
#include "search.hpp"
#include "../invariants/invariants.hpp"
#include <NTL/lzz_pX.h>
#include <charconv>
#include <istream>
#include <ostream>
#include <sstream>

namespace census::mw {
namespace {
std::uint64_t integer(const std::string &text) {
    std::uint64_t value;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        throw std::invalid_argument("expected a decimal nonnegative integer");
    return value;
}

std::string code(const P &p, unsigned q) {
    Z n = 0;
    for (int i = NTL::deg(p); i >= 0; --i) {
        n *= q;
        n += NTL::rep(NTL::coeff(p, i));
    }
    return n.get_str();
}

void write_point(std::ostream &out, const Point &p, unsigned q) {
    if (p.identity) {
        out << "[]";
        return;
    }
    out << "[\"" << code(p.x.n, q) << "\",\"" << code(p.x.d, q) << "\",\"" << code(p.y.n, q) << "\",\""
        << code(p.y.d, q) << "\"]";
}

void write_points(std::ostream &out, const std::vector<Point> &points, unsigned q) {
    out << '[';
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (i)
            out << ',';
        write_point(out, points[i], q);
    }
    out << ']';
}
}

void run(std::istream &input, std::ostream &output) {
    std::string line;
    std::size_t line_number = 0;
    LPolynomialCounter counter;
    while (std::getline(input, line)) {
        ++line_number;
        try {
            std::istringstream row(line);
            std::string field, key, bound, extra;
            if (!(row >> field))
                continue;
            if (!(row >> key >> bound) || row >> extra)
                throw std::invalid_argument("expected q key bound");
            const auto q = integer(field), b = integer(bound);
            if (q != 2 && q != 3)
                throw std::invalid_argument("q must be 2 or 3");
            if (b > (q == 2 ? 19 : 6))
                throw std::invalid_argument("section bound exceeds 19 over F_2 or 6 over F_3");
            const auto model = model_from_key(q, integer(key));
            if (model.status != "partial")
                throw std::invalid_argument("requires an everywhere minimal elliptic K3 model");
            NTL::zz_pPush context(q);
            const auto local = local_models(model);
            const auto torsion = complete_torsion(model, local);
            const auto sign = functional_equation_sign(local, q);
            const auto lfun = counter.compute(model, local, sign);
            const auto derived = derived_invariants(model, local, torsion, lfun);
            const Curve curve(model, local);
            std::array<std::uint64_t, 5> codes;
            for (int i = 0; i < 5; ++i)
                codes[i] = std::stoull(polynomial_code(polynomial(model.affine[i]), q));
            std::vector<Section> found;
            if (q == 2)
                polesieve(codes, b, found);
            else
                search3(codes, b, found);
            std::vector<Point> points;
            for (const auto &section : found) {
                const P denominator = decode(section.denominator, q);
                Point p(Rational(decode(section.x, q), denominator * denominator),
                        Rational(decode(section.y, q), denominator * denominator * denominator));
                if (!curve.contains(p))
                    throw std::runtime_error("search returned a point outside the curve");
                points.push_back(p);
            }
            const auto lattice = build(curve, points);
            Q maximum = 0;
            for (const auto &fibre : local.fibres)
                maximum += fibre.degree * maximum_correction(fibre);
            const Q missing_height = 6 + 2 * b - maximum;
            const Q mu = covering_bound(lattice.gram);
            const bool certified =
                int(lattice.basis.size()) == derived.rank && (derived.rank == 0 || mu < missing_height);
            output << "{\"q\":" << q << ",\"key\":" << model.key << ",\"bound\":" << b
                   << ",\"rank\":" << derived.rank << ",\"sections\":";
            write_points(output, points, q);
            output << ",\"basis\":";
            write_points(output, lattice.basis, q);
            output << ",\"gram\":[";
            for (std::size_t i = 0; i < lattice.gram.size(); ++i) {
                if (i)
                    output << ',';
                output << '[';
                for (std::size_t j = 0; j < lattice.gram.size(); ++j) {
                    if (j)
                        output << ',';
                    output << '"' << lattice.gram[i][j] << '"';
                }
                output << ']';
            }
            output << "],\"determinant\":\"" << determinant(lattice.gram) << "\",\"covering_bound\":\"" << mu
                   << "\",\"missing_height_bound\":\"" << missing_height
                   << "\",\"certified\":" << (certified ? "true" : "false") << "}\n";
        } catch (const std::exception &error) {
            throw std::runtime_error("line " + std::to_string(line_number) + ": " + error.what());
        }
    }
    if (input.bad())
        throw std::runtime_error("could not read standard input");
    output.flush();
    if (!output)
        throw std::runtime_error("could not write standard output");
}
}
