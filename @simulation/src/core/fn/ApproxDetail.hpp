#pragma once

#include "core/constant/ApproxCoefficients.hpp"

#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::core::approx::detail {

inline constexpr double Ln2 = 0x1.62e42fefa39efp-1;
inline constexpr double Ln2Low = 0x1.abc9e3b39803fp-56;   // ln 2 - Ln2
inline constexpr double Log2e = 0x1.71547652b82fep+0;
inline constexpr double Log2Of10 = 0x1.a934f0979a371p+1;
inline constexpr double Log2Of10Low = 0x1.7f2495fb7fa6dp-53;
inline constexpr double Log10Of2 = 0x1.34413509f79ffp-2;
inline constexpr double Log10Of2Low = -0x1.9dc1da994fd21p-59;
inline constexpr double Log10OfE = 0x1.bcb7b1526e50ep-2;
inline constexpr double Infinity = std::numeric_limits<double>::infinity();
inline constexpr double Nan = std::numeric_limits<double>::quiet_NaN();

// Deterministic Estrin (1960) tree evaluation using explicit std::fma (halves FMA latency depth
// vs sequential Horner while keeping bit-identical rounding across macOS arm64 and Windows x64;
// docs/credits/numerics.md).
template<size_t N> inline double horner(const double (&c)[N], double t) {
    if constexpr (N == 1) {
        return c[0];
    } else if constexpr (N == 2) {
        return std::fma(c[1], t, c[0]);
    } else if constexpr (N == 3) {
        return std::fma(c[2], t * t, std::fma(c[1], t, c[0]));
    } else if constexpr (N == 4) {
        const double t2 = t * t;
        return std::fma(std::fma(c[3], t, c[2]), t2, std::fma(c[1], t, c[0]));
    } else {
        constexpr size_t Half = (N + 1) / 2;
        double next[Half];
        for (size_t i = 0; i < N / 2; ++i) next[i] = std::fma(c[2 * i + 1], t, c[2 * i]);
        if constexpr (N % 2 == 1) next[Half - 1] = c[N - 1];
        return horner(next, t * t);
    }
}

// 2^k for -1022 <= k <= 1023, from its bits.
inline double power2(int k) { return std::bit_cast<double>(uint64_t(k + 1023) << 52); }

// e * 2^k for -1100 < k < 1100, through two factors where 2^k alone is not a normal double.
inline double scale(double e, int k) {
    if (k > 1000 || k < -1000) {
        e *= power2(k / 2);
        k -= k / 2;
    }
    return e * power2(k);
}

// e^r for |r| <= ln 2 / 2: 1 + r * p(r).
inline double expKernel(double r) { return std::fma(r, horner(coefficients::ExpRest, r), 1.0); }

// e^x - 1 for |r| <= ln 2 / 2, without the cancellation of e^x - 1.
inline double expm1Kernel(double r) { return r * horner(coefficients::ExpRest, r); }

// log m for sqrt(1/2) <= m < sqrt(2): 2 atanh(s) with s = (m - 1) / (m + 1), exact at m = 1.
inline double logKernel(double m) {
    const double s = (m - 1) / (m + 1);
    return s * horner(coefficients::LogOdd, s * s);
}

// x = m * 2^k with sqrt(1/2) <= m < sqrt(2), for finite x > 0.
inline double split(double x, int& k) {
    k = 0;
    if (x < 0x1p-1022) {   // subnormal: lift it into the normal range first
        x *= 0x1p54;
        k = -54;
    }
    const uint64_t bits = std::bit_cast<uint64_t>(x);
    k += int(bits >> 52) - 1023;
    double m = std::bit_cast<double>((bits & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL);
    if (m > 0x1.6a09e667f3bcdp+0) {
        m *= 0.5;
        k += 1;
    }
    return m;
}

// 2^(t + u) for finite t and |u| <= ulp(t), as e^((t - k + u) ln 2) * 2^k with k the nearest
// integer to t.
inline double exp2(double t, double u) {
    if (t > 1025) return Infinity;
    if (t < -1100) return 0;
    const double k = std::nearbyint(t);
    return scale(expKernel(((t - k) + u) * Ln2), int(k));
}

} // namespace derivean::core::approx::detail
