#pragma once
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::world {
using Integer = boost::multiprecision::cpp_int;

inline Integer powerOfTwo(int exponent) {
    Integer scale = 0;
    boost::multiprecision::bit_set(scale, static_cast<unsigned>(exponent));
    return scale;
}

// Convert the binary64 significand and its power of two separately, including for subnormals.
inline boost::multiprecision::cpp_rational rationalCoordinate(double value) {
    if (value == 0) {
        return 0;
    }
    int exponent = 0;
    const double fraction = std::frexp(value, &exponent);
    constexpr int digits = std::numeric_limits<double>::digits;
    const auto significand = static_cast<std::int64_t>(std::ldexp(fraction, digits));
    const auto scale = powerOfTwo(std::abs(exponent - digits));
    if (exponent >= digits) {
        return boost::multiprecision::cpp_rational(significand * scale);
    }
    return {significand, scale};
}

// Return value / 2^scale. Extract the leading 64 bits of each term separately.
// A common integer right shift would erase small but significant offsets.
inline double scaledInteger(const Integer& value, int scale) {
    if (value == 0) {
        return 0;
    }
    const Integer magnitude = abs(value);
    const int discarded = std::max(0, static_cast<int>(boost::multiprecision::msb(magnitude)) - 63);
    const Integer leading = magnitude >> discarded;
    return value.sign() * std::ldexp(leading.convert_to<double>(), discarded - scale);
}
} // namespace derivean::world
