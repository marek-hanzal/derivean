#pragma once

#include <cmath>

// The length of a vector from its components, √(a² + b²) or √(a² + b² + c²), in place of std::hypot,
// which is each platform's own (docs/windows.md, "The C maths library"). The squares are summed by
// explicit fma and the square root is IEEE's, correctly rounded, so the bits are the same on macOS and
// Windows. Within about one ulp of the exact length, two for three components, while the squares stay
// normal doubles: components between 1e-150 and 1e150 in size, and any float (testExact holds the
// bound). Beyond that, where hypot stays accurate, it overflows to ∞ or loses its relative accuracy;
// no physical quantity of the simulation comes near. exact::hypot would be correctly rounded, but it
// costs a call per length and has no form with three components. The float overloads compute in
// double, then round to float.

namespace derivean::sim {

inline double magnitude(double a, double b) noexcept { return std::sqrt(std::fma(a, a, b * b)); }
inline double magnitude(double a, double b, double c) noexcept { return std::sqrt(std::fma(a, a, std::fma(b, b, c * c))); }
inline float magnitude(float a, float b) noexcept { return float(magnitude(double(a), double(b))); }
inline float magnitude(float a, float b, float c) noexcept { return float(magnitude(double(a), double(b), double(c))); }

// Any other argument type, or a mix of float and double, is a compile error, so that no call picks
// its precision by conversion.
template<typename A, typename B> void magnitude(A, B) = delete;
template<typename A, typename B, typename C> void magnitude(A, B, C) = delete;

} // namespace derivean::sim
