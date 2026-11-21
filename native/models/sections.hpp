#pragma once

#include "model.hpp"
#include "weierstrass.hpp"
#include <gmpxx.h>
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace census::sections {
using P = NTL::zz_pX;
using Q = mpq_class;

inline Q fraction(int n, int d) {
    return Q(n) / d;
}

inline P decode(std::uint64_t n, unsigned q) {
    P f;
    for (int i = 0; n; ++i, n /= q)
        NTL::SetCoeff(f, i, n % q);
    return f;
}

struct Rational {
    P n, d;
    Rational(long value = 0) : n(value), d(1) {}
    Rational(const P &value) : n(value), d(1) {}
    Rational(P numerator, P denominator) : n(std::move(numerator)), d(std::move(denominator)) {
        if (NTL::IsZero(d))
            throw std::runtime_error("zero rational denominator");
        const P common = NTL::GCD(n, d);
        n /= common;
        d /= common;
        const auto leading = NTL::LeadCoeff(d);
        n /= leading;
        d /= leading;
    }
};

inline Rational operator+(const Rational &a, const Rational &b) {
    return {a.n * b.d + b.n * a.d, a.d * b.d};
}
inline Rational operator-(const Rational &a, const Rational &b) {
    return {a.n * b.d - b.n * a.d, a.d * b.d};
}
inline Rational operator-(const Rational &a) {
    return {-a.n, a.d};
}
inline Rational operator*(const Rational &a, const Rational &b) {
    return {a.n * b.n, a.d * b.d};
}
inline Rational operator/(const Rational &a, const Rational &b) {
    return {a.n * b.d, a.d * b.n};
}
inline bool operator==(const Rational &a, const Rational &b) {
    return a.n == b.n && a.d == b.d;
}

struct Point {
    Rational x, y;
    bool identity = true;
    Point() = default;
    Point(Rational x0, Rational y0) : x(std::move(x0)), y(std::move(y0)), identity(false) {}
};

inline bool operator==(const Point &a, const Point &b) {
    if (a.identity || b.identity)
        return a.identity == b.identity;
    return a.x == b.x && a.y == b.y;
}

using census::valuation;

inline int valuation(const Rational &f, const P &pi) {
    return NTL::IsZero(f.n) ? infinite_valuation : valuation(f.n, pi) - valuation(f.d, pi);
}

inline Rational reciprocal(const Rational &f, int weight) {
    if (NTL::IsZero(f.n))
        return f;
    P n = NTL::reverse(f.n), d = NTL::reverse(f.d);
    const int shift = weight + NTL::deg(f.d) - NTL::deg(f.n);
    if (shift >= 0)
        NTL::LeftShift(n, n, shift);
    else
        NTL::LeftShift(d, d, -shift);
    return {n, d};
}

struct HeightChart : WeierstrassInvariants {
    std::array<Rational, 5> a;
    P c4;

    explicit HeightChart(const Coefficients &coefficients)
        : WeierstrassInvariants(coefficients), c4(b2 * b2 - 24 * b4) {
        for (int i = 0; i < 5; ++i)
            a[i] = Rational(coefficients[i]);
    }

    Q correction(const Rational &x, const Rational &y, const P &pi, int vd) const {
        const auto &[a1, a2, a3, a4, a6] = a;
        const int f2 = valuation(Rational(2) * y + a1 * x + a3, pi);
        if (valuation(Rational(3) * x * x + Rational(2) * a2 * x + a4 - a1 * y, pi) <= 0 || f2 <= 0)
            return 0;
        if (valuation(c4, pi) == 0) {
            const Q alpha = std::min(fraction(1, 2), fraction(f2, vd));
            return vd * alpha * (1 - alpha);
        }
        const int f3 = valuation(Rational(3) * x * x * x * x + b2 * x * x * x + Rational(3) * b4 * x * x +
                                     Rational(3) * b6 * x + b8,
                                 pi);
        return f3 >= 3 * f2 ? fraction(2 * f2, 3) : fraction(f3, 4);
    }
};

struct Curve {
    HeightChart affine, infinity;
    struct Place {
        P pi;
        int degree, vd;
        bool infinity;
    };
    std::vector<Place> places;

    Curve(const Model &model, const LocalModels &local)
        : affine(polynomials(model.affine)), infinity(polynomials(model.infinity)) {
        for (const auto &row : local.fibres) {
            const bool inf = row.place == "inf";
            places.push_back({inf ? polynomial({0, 1}) : decode(std::stoull(row.place), model.q), row.degree,
                              row.discriminant_valuation, inf});
        }
    }

    Point negate(const Point &p) const {
        return p.identity ? p : Point(p.x, -p.y - affine.a[0] * p.x - affine.a[2]);
    }

    Point add(const Point &p, const Point &s) const {
        if (p.identity)
            return s;
        if (s.identity)
            return p;
        const auto &[a1, a2, a3, a4, a6] = affine.a;
        Rational slope;
        if (p.x == s.x) {
            if (s == negate(p))
                return {};
            slope = (Rational(3) * p.x * p.x + Rational(2) * a2 * p.x + a4 - a1 * p.y) /
                    (Rational(2) * p.y + a1 * p.x + a3);
        } else
            slope = (s.y - p.y) / (s.x - p.x);
        const Rational intercept = p.y - slope * p.x;
        const Rational x = slope * slope + a1 * slope - a2 - p.x - s.x;
        return {x, -(slope + a1) * x - intercept - a3};
    }

    Point mul(Point p, mpz_class n) const {
        if (n < 0) {
            p = negate(p);
            n = -n;
        }
        Point sum;
        while (n > 0) {
            if (mpz_odd_p(n.get_mpz_t()))
                sum = add(sum, p);
            n /= 2;
            if (n > 0)
                p = add(p, p);
        }
        return sum;
    }

    bool contains(const Point &p) const {
        if (p.identity)
            return true;
        const auto &a = affine.a;
        return p.y * p.y + a[0] * p.x * p.y + a[2] * p.y ==
               p.x * p.x * p.x + a[1] * p.x * p.x + a[3] * p.x + a[4];
    }

    Q pairing(const Point &p, const Point &s) const {
        return (height(add(p, s)) - height(p) - height(s)) / 2;
    }

    Q height(const Point &p) const {
        if (p.identity)
            return 0;
        Q value = 4 + NTL::deg(p.x.d) + std::max(0L, NTL::deg(p.x.n) - NTL::deg(p.x.d) - 4);
        for (const auto &place : places) {
            const Rational x = place.infinity ? reciprocal(p.x, 4) : p.x;
            const Rational y = place.infinity ? reciprocal(p.y, 6) : p.y;
            value -= place.degree * (place.infinity ? infinity : affine).correction(x, y, place.pi, place.vd);
        }
        if (value < 0)
            throw std::runtime_error("negative section height");
        return value;
    }
};

inline Q maximum_correction(const LocalFibre &f) {
    if (f.type == "I")
        return fraction((f.index / 2) * (f.index - f.index / 2), f.index);
    if (f.type == "I*")
        return fraction(f.index + 4, 4);
    if (f.type == "III")
        return fraction(1, 2);
    if (f.type == "IV")
        return fraction(2, 3);
    if (f.type == "IV*")
        return fraction(4, 3);
    if (f.type == "III*")
        return fraction(3, 2);
    if (f.type == "II" || f.type == "II*")
        return 0;
    throw std::runtime_error("unknown Kodaira type in torsion bound");
}

}
