#pragma once

#include "core/fn/ApproxDetail.hpp"

// Approximations for the simulation's hot maths calls: exp, exp10, expm1, log, log2, log10,
// log1p, pow, tanh, sinh, atanh and cbrt; sine, cosine, tangent and arcs are in ApproxAngle.hpp,
// the error function in ApproxErf.hpp. Rare calls use the correctly rounded core/fn/Exact.hpp
// instead. The reductions follow Muller and Cody and Waite (docs/credits/numerics.md).
//
// Built only from + - * /, sqrt, fma and exact bit operations, each rounded as IEEE 754 says, with
// every polynomial and every a * b + c written as explicit fma, so that no compiler contracts it
// differently: the same bits on macOS and Windows.
// Bounds, relative to the exact value, over every finite argument where the result is normal:
//   double  1e-10;  float  1 ulp.
// Overloads exist for float and double only. Any other argument type, or a mix, is a compile error.

namespace derivean::core::approx {

// e^x, x reduced by ln 2 in two parts (Cody and Waite, docs/credits/numerics.md).
inline double exp(double x) {
    if (!(x > -746)) return x == x ? 0.0 : x;   // NaN passes through
    if (x > 710) return detail::Infinity;
    const double k = std::nearbyint(x * detail::Log2e);
    const double r = std::fma(-k, detail::Ln2Low, std::fma(-k, detail::Ln2, x));
    return detail::scale(detail::expKernel(r), int(k));
}
inline float exp(float x) { return float(exp(double(x))); }

// 10^x via double-double x * log2(10) reduction. exp10(0) = 1 exactly.
inline double exp10(double x) {
    if (x == 0.0) return 1.0;
    if (!(x > -332.0)) return x == x ? 0.0 : x;
    if (x > 309.0) return detail::Infinity;
    const double t = x * detail::Log2Of10;
    const double u = std::fma(x, detail::Log2Of10Low, std::fma(x, detail::Log2Of10, -t));
    return detail::exp2(t, u);
}
inline float exp10(float x) { return float(exp10(double(x))); }

// e^x - 1, accurate near 0 where e^x - 1 cancels. expm1(0) = 0 exactly.
inline double expm1(double x) {
    if (std::abs(x) <= 0.34657359027997264) return detail::expm1Kernel(x);
    return exp(x) - 1;
}
inline float expm1(float x) { return float(expm1(double(x))); }

// Natural logarithm, k ln 2 added with ln 2 in two parts. log(1) = 0 exactly.
inline double log(double x) {
    if (!(x > 0)) return x == 0 ? -detail::Infinity : detail::Nan;
    if (x == detail::Infinity) return x;
    int k;
    const double m = detail::split(x, k);
    return std::fma(double(k), detail::Ln2, std::fma(double(k), detail::Ln2Low, detail::logKernel(m)));
}
inline float log(float x) { return float(log(double(x))); }

// Logarithm to base 2. log2(2^k) = k exactly.
inline double log2(double x) {
    if (!(x > 0)) return x == 0 ? -detail::Infinity : detail::Nan;
    if (x == detail::Infinity) return x;
    int k;
    const double m = detail::split(x, k);
    return std::fma(detail::logKernel(m), detail::Log2e, double(k));
}
inline float log2(float x) { return float(log2(double(x))); }

// Logarithm to base 10. log10(1) = 0 exactly.
inline double log10(double x) {
    if (!(x > 0)) return x == 0 ? -detail::Infinity : detail::Nan;
    if (x == detail::Infinity) return x;
    int k;
    const double m = detail::split(x, k);
    return std::fma(double(k), detail::Log10Of2,
                    std::fma(double(k), detail::Log10Of2Low, detail::logKernel(m) * detail::Log10OfE));
}
inline float log10(float x) { return float(log10(double(x))); }

// log(1 + x), cancellation-free near 0 via 2 atanh(x / (2 + x)). log1p(0) = 0 exactly.
inline double log1p(double x) {
    if (!(x > -1.0)) return x == -1.0 ? -detail::Infinity : detail::Nan;
    if (x == detail::Infinity) return x;
    if (std::abs(x) <= 0.25) {
        const double s = x / (x + 2.0);
        return s * detail::horner(coefficients::LogOdd, s * s);
    }
    return x > 1.0e16 ? log(x) : log(1.0 + x);
}
inline float log1p(float x) { return float(log1p(double(x))); }

// x^y. x^0 = 1 and 1^y = 1 exactly, 0^y = 0 for y > 0.
inline double pow(double x, double y) {
    if (y == 0 || x == 1) return 1;
    if (x != x || y != y) return detail::Nan;
    const double a = std::abs(x);
    if (std::abs(y) == detail::Infinity) return a == 1 ? 1 : (a > 1) == (y > 0) ? detail::Infinity : 0.0;
    const bool whole = std::nearbyint(y) == y;
    const bool odd = whole && std::nearbyint(0.5 * y) != 0.5 * y;
    const double sign = std::signbit(x) && odd ? -1 : 1;
    if (a == 0) return sign * (y > 0 ? 0.0 : detail::Infinity);
    if (a == detail::Infinity) return sign * (y > 0 ? detail::Infinity : 0.0);
    if (x < 0 && !whole) return detail::Nan;
    int k;
    const double m = detail::split(a, k);
    const double p = detail::logKernel(m) * detail::Log2e;
    const double l = double(k) + p;
    const double e = (double(k) - l) + p;
    const double t = y * l;
    const double u = std::fma(y, e, std::fma(y, l, -t));
    return sign * detail::exp2(t, u);
}
inline float pow(float x, float y) { return float(pow(double(x), double(y))); }

// Hyperbolic tangent. Odd, increasing to within the bound, |tanh| <= 1, tanh(0) = 0.
inline double tanh(double x) {
    const double a = std::abs(x);
    if (a > 22) return std::copysign(1.0, x);   // tanh(22) rounds to 1 in double
    const double e = expm1(2 * a);
    return std::copysign(e / (e + 2), x);
}
inline float tanh(float x) { return float(tanh(double(x))); }

// Hyperbolic sine. Odd, increasing to within the bound, sinh(0) = 0 (FDLIBM form, docs/credits/numerics.md).
inline double sinh(double x) {
    const double a = std::abs(x);
    if (a > 0x1.633ce8fb9f87dp+9) return std::copysign(detail::Infinity, x);
    if (a > 22) {
        const double h = exp(0.5 * a);
        return std::copysign(0.5 * h * h, x);
    }
    const double e = expm1(a);
    return std::copysign(0.5 * (e + e / (e + 1)), x);
}
inline float sinh(float x) { return float(sinh(double(x))); }

// Inverse hyperbolic tangent. Odd, increasing to within the bound, atanh(0) = 0.
inline double atanh(double x) {
    const double a = std::abs(x);
    if (!(a < 1)) return a == 1 ? std::copysign(detail::Infinity, x) : detail::Nan;
    if (a <= 0.17157287525380990) return x * (0.5 * detail::horner(coefficients::LogOdd, x * x));
    return std::copysign(0.5 * log((1 + a) / (1 - a)), x);
}
inline float atanh(float x) { return float(atanh(double(x))); }

// Cube root. Odd, increasing to within the bound, cbrt(1) = 1.
inline double cbrt(double x) {
    if (x == 0 || x != x || std::abs(x) == detail::Infinity) return x;
    double a = std::abs(x);
    int k = 0;
    if (a < 0x1p-1022) {
        a *= 0x1p54;
        k = -54;
    }
    const uint64_t bits = std::bit_cast<uint64_t>(a);
    k += int(bits >> 52) - 1023;
    const double m = std::bit_cast<double>((bits & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL);   // [1, 2)
    const int q = (k >= 0 ? k : k - 2) / 3;
    const int r = k - 3 * q;
    constexpr double Steps[] = {1.0, 0x1.428a2f98d728bp+0, 0x1.965fea53d6e3dp+0};   // 2^(r/3)
    const double v = m * detail::power2(r);
    double y = detail::horner(coefficients::CbrtStart, m) * Steps[r];
    for (int step = 0; step < 2; ++step) {
        const double y3 = y * y * y;
        y += y * (v - y3) / std::fma(2.0, y3, v);
    }
    return std::copysign(y * detail::power2(q), x);
}
inline float cbrt(float x) { return float(cbrt(double(x))); }

#define DERIVEAN_APPROX_ONLY_FLOATS(name) template<typename T> void name(T) = delete;
DERIVEAN_APPROX_ONLY_FLOATS(exp)
DERIVEAN_APPROX_ONLY_FLOATS(exp10)
DERIVEAN_APPROX_ONLY_FLOATS(expm1)
DERIVEAN_APPROX_ONLY_FLOATS(log)
DERIVEAN_APPROX_ONLY_FLOATS(log2)
DERIVEAN_APPROX_ONLY_FLOATS(log10)
DERIVEAN_APPROX_ONLY_FLOATS(log1p)
DERIVEAN_APPROX_ONLY_FLOATS(tanh)
DERIVEAN_APPROX_ONLY_FLOATS(sinh)
DERIVEAN_APPROX_ONLY_FLOATS(atanh)
DERIVEAN_APPROX_ONLY_FLOATS(cbrt)
#undef DERIVEAN_APPROX_ONLY_FLOATS
template<typename A, typename B> void pow(A, B) = delete;

} // namespace derivean::core::approx
