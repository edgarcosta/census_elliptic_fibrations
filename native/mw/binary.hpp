#pragma once
#include <cstdint>
namespace census::mw::f2 {
using U = std::uint64_t;
inline int degree(U x) {
    return x ? 63 - __builtin_clzll(x) : -1;
}
inline U rem(U a, U b) {
    int d = degree(b);
    while (a && degree(a) >= d)
        a ^= b << (degree(a) - d);
    return a;
}
inline U mul(U a, U b) {
    U r = 0;
    while (b) {
        if (b & 1)
            r ^= a;
        a <<= 1;
        b >>= 1;
    }
    return r;
}
inline U gcd(U a, U b) {
    while (b) {
        U r = rem(a, b);
        a = b;
        b = r;
    }
    return a;
}
}
