#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::world {
// Round the square root of an exact nonnegative ratio to binary64. Compare the
// unrounded square against the midpoint squared, including for subnormals.
[[nodiscard]] inline double roundFaceRoot(const boost::multiprecision::cpp_rational& squared) {
    if (squared == 0) {
        return 0;
    }
    Integer dividend = numerator(squared);
    Integer divisor = denominator(squared);
    const int difference = static_cast<int>(boost::multiprecision::msb(dividend)) -
                           static_cast<int>(boost::multiprecision::msb(divisor));
    const bool belowPower = dividend * powerOfTwo(std::max(-difference, 0)) <
                            divisor * powerOfTwo(std::max(difference, 0));
    const int squareExponent = difference - static_cast<int>(belowPower);
    const int rootExponent = (squareExponent - static_cast<int>(squareExponent < 0)) / 2;
    constexpr int digits = std::numeric_limits<double>::digits;
    const int spacing = std::max(std::numeric_limits<double>::min_exponent - digits, rootExponent - (digits - 1));
    dividend *= powerOfTwo(std::max(-2 * spacing, 0));
    divisor *= powerOfTwo(std::max(2 * spacing, 0));
    const Integer quotient = dividend / divisor;
    Integer significand = sqrt(quotient);
    const Integer twiceMidpoint = 2 * significand + 1;
    const Integer squaredMidpoint = divisor * twiceMidpoint * twiceMidpoint;
    const Integer scaledSquare = 4 * dividend;
    if (scaledSquare > squaredMidpoint ||
        (scaledSquare == squaredMidpoint && boost::multiprecision::bit_test(significand, 0))) {
        ++significand;
    }
    return std::ldexp(significand.convert_to<double>(), spacing);
}
} // namespace derivean::world
