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
    int exponent = static_cast<int>(boost::multiprecision::msb(magnitude)) -
                   static_cast<int>(boost::multiprecision::msb(denominatorValue)) - fractionBits;
    if (exponent < 0) {
        magnitude *= powerOfTwo(-exponent);
    } else {
        denominatorValue *= powerOfTwo(exponent);
    }
    Integer significand, remainder;
    boost::multiprecision::divide_qr(magnitude, denominatorValue, significand, remainder);
    if (!boost::multiprecision::bit_test(significand, fractionBits)) {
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
    // Even carry out of the significand is exactly representable. Apply the exponent
    // afterwards, preserving the existing binary64 underflow and overflow rounding.
    const double rounded = std::ldexp(significand.convert_to<double>(), exponent);
    return negative ? -rounded : rounded;
}
} // namespace derivean::world
