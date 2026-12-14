#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"

namespace derivean::world {
[[nodiscard]] inline double roundRationalToBinary64(const boost::multiprecision::cpp_rational& value) {
    if (value == 0) {
        return 0;
    }
    const bool negative = value < 0;
    Integer magnitude = abs(numerator(value));
    Integer denominatorValue = denominator(value);
    constexpr int fractionBits = std::numeric_limits<double>::digits - 1;
    constexpr int minimumExponent = std::numeric_limits<double>::min_exponent - std::numeric_limits<double>::digits;
    const int normalExponent = static_cast<int>(boost::multiprecision::msb(magnitude)) -
                               static_cast<int>(boost::multiprecision::msb(denominatorValue)) - fractionBits;
    // IEEE 754-2019 §§3.3 and 4.3.1. Use the subnormal spacing before rounding to nearest, ties to even.
    int exponent = std::max(normalExponent, minimumExponent);
    if (exponent < 0) {
        magnitude *= powerOfTwo(-exponent);
    } else {
        denominatorValue *= powerOfTwo(exponent);
    }
    Integer significand, remainder;
    boost::multiprecision::divide_qr(magnitude, denominatorValue, significand, remainder);
    if (exponent > minimumExponent && !boost::multiprecision::bit_test(significand, fractionBits)) {
        // The leading-bit difference can overestimate the exponent by one.
        --exponent;
        significand += significand;
        remainder += remainder;
        if (remainder >= denominatorValue) {
            ++significand;
            remainder -= denominatorValue;
        }
    }
    const Integer twiceRemainder = remainder + remainder;
    if (twiceRemainder > denominatorValue ||
        (twiceRemainder == denominatorValue && boost::multiprecision::bit_test(significand, 0))) {
        ++significand;
    }
    // Carry out of the significand is exact too. Apply the exponent after the only rounding step.
    const double rounded = std::ldexp(significand.convert_to<double>(), exponent);
    return negative ? -rounded : rounded;
}
} // namespace derivean::world
