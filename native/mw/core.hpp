#pragma once
#include "../models/sections.hpp"
#include <numeric>
#include <iosfwd>

namespace census::mw {
using namespace sections;
using Z = mpz_class;
using Matrix = std::vector<std::vector<Q>>;
Q determinant(const Matrix &);
std::vector<Q> solve(const Matrix &, const std::vector<Q> &);
struct Lattice {
    std::vector<Point> basis;
    Matrix gram;
};
Lattice build(const Curve &, const std::vector<Point> &);
Q covering_bound(const Matrix &);
void run(std::istream &, std::ostream &);
}
