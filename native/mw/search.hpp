#pragma once
#include <array>
#include <cstdint>
#include <vector>
namespace census::mw {
struct Section {
    std::uint64_t x, denominator, y;
};
void polesieve(const std::array<std::uint64_t, 5> &, int, std::vector<Section> &);
void search3(const std::array<std::uint64_t, 5> &, int, std::vector<Section> &);
}
