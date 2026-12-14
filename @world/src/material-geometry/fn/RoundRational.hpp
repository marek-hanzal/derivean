#pragma once
#include "material-geometry/fn/ScaledInteger.hpp"

namespace derivean::world {
// Round a signed ratio with a positive denominator to binary64, once and with ties to even.
// IEEE 754-2019 §§3.3 and 4.3.1.
[[nodiscard]] inline double roundRatioToBinary64(const Integer& numerator, const Integer& denominator) {
    if (numerator == 0) {
        return 0;
    }
    constexpr int digits = std::numeric_limits<double>::digits;
    constexpr int minimumSpacingExponent = std::numeric_limits<double>::min_exponent - digits;
    const Integer magnitude = abs(numerator);
    const int difference = static_cast<int>(boost::multiprecision::msb(magnitude)) -
                           static_cast<int>(boost::multiprecision::msb(denominator));
    // The binary exponent of the quotient is either difference or difference - 1.
    int spacing = std::max(minimumSpacingExponent, difference - digits);
    const Integer dividend = magnitude * powerOfTwo(std::max(-spacing, 0));
    Integer divisor = denominator * powerOfTwo(std::max(spacing, 0));
    if (dividend >= divisor * powerOfTwo(digits)) {
        divisor *= 2;
        ++spacing;
    }
    Integer significand = dividend / divisor;
    const Integer twiceRemainder = 2 * (dividend - significand * divisor);
    if (twiceRemainder > divisor || (twiceRemainder == divisor && boost::multiprecision::bit_test(significand, 0))) {
        ++significand;
    }
    return numerator.sign() * std::ldexp(significand.convert_to<double>(), spacing);
}

[[nodiscard]] inline double roundRationalToBinary64(const boost::multiprecision::cpp_rational& value) {
    return roundRatioToBinary64(numerator(value), denominator(value));
}
} // namespace derivean::world
