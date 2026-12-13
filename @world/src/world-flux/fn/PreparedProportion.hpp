#pragma once

#include "world-flux/schema/PreparedProportion.hpp"

#include <bit>
#include <stdexcept>

namespace derivean::world::flux {

// Fixed denominator for a sequence of exact shares. With base B = 2^64
// and normalized D in [B²/2, B²), the reciprocal is floor((B³-1)/D)-B.
// Compute its 64 bits once by doubling the initial remainder B²-D.
[[nodiscard]] inline PreparedProportion prepareProportion(UnsignedCount denominator) {
    if (denominator == 0) {
        throw std::invalid_argument("A proportional allocation requires a nonzero denominator");
    }
    const auto upper = static_cast<std::uint64_t>(denominator >> 64U);
    const auto shift = static_cast<unsigned>(upper == 0 ? 64 + std::countl_zero(static_cast<std::uint64_t>(denominator))
                                                        : std::countl_zero(upper));
    denominator <<= shift;
    auto remainder = UnsignedCount{0} - denominator;
    std::uint64_t reciprocal = 0;
    for (unsigned bit = 0; bit < 64U; ++bit) {
        const bool carry = (remainder >> 127U) != 0;
        remainder <<= 1U;
        reciprocal <<= 1U;
        if (carry || remainder >= denominator) {
            remainder -= denominator;
            ++reciprocal;
        }
    }
    if (remainder == 0) {
        --reciprocal;
    }
    return {denominator, reciprocal, shift};
}

namespace allocation {

// Möller & Granlund (2011), Algorithm 5, docs/credits.md. Append one word
// to a remainder below D. All word arithmetic wraps modulo its own width.
inline std::uint64_t divideNextWord(UnsignedCount& remainder, std::uint64_t next,
                                    const PreparedProportion& prepared) noexcept {
    const auto denominator = prepared.normalizedDenominator;
    const auto estimate = remainder + prepared.reciprocal * (remainder >> 64U);
    auto digit = static_cast<std::uint64_t>(estimate >> 64U);
    remainder = (remainder << 64U) + next - denominator * digit - denominator;
    ++digit;
    if (static_cast<std::uint64_t>(remainder >> 64U) >= static_cast<std::uint64_t>(estimate)) {
        --digit;
        remainder += denominator;
    }
    if (remainder >= denominator) {
        ++digit;
        remainder -= denominator;
    }
    return digit;
}

} // namespace allocation

// Same rounding as the one-off proportion overload. The caller reuses the
// prepared divisor across a batch instead of repeating the reciprocal setup.
[[nodiscard]] inline QuantityCount proportion(QuantityCount value, UnsignedCount numerator,
                                              const PreparedProportion& prepared) {
    const auto denominator = prepared.normalizedDenominator >> prepared.shift;
    if (numerator > denominator) {
        throw std::invalid_argument("A proportional allocation cannot exceed its budget");
    }
    if (numerator == denominator) {
        return value;
    }
    const auto magnitude =
        value < 0 ? UnsignedCount{0} - static_cast<UnsignedCount>(value) : static_cast<UnsignedCount>(value);
    const auto multiplier = numerator << prepared.shift;
    const auto lower = [](UnsignedCount operand) {
        return static_cast<std::uint64_t>(operand);
    };

    // Form the four-word product exactly. Its high pair is less than the
    // normalized divisor because the unscaled fraction is less than one.
    const auto bottom = static_cast<UnsignedCount>(lower(magnitude)) * lower(multiplier);
    const auto firstCross = (magnitude >> 64U) * lower(multiplier) + (bottom >> 64U);
    const auto secondCross = (multiplier >> 64U) * lower(magnitude) + lower(firstCross);
    auto remainder = (magnitude >> 64U) * (multiplier >> 64U) + (firstCross >> 64U) + (secondCross >> 64U);
    const auto high = allocation::divideNextWord(remainder, lower(secondCross), prepared);
    const auto low = allocation::divideNextWord(remainder, lower(bottom), prepared);
    auto quotient = (static_cast<UnsignedCount>(high) << 64U) + low;
    const auto complement = prepared.normalizedDenominator - remainder;
    if (remainder > complement || (remainder == complement && quotient % 2U != 0)) {
        ++quotient;
    }
    return static_cast<QuantityCount>(value < 0 ? UnsignedCount{0} - quotient : quotient);
}

} // namespace derivean::world::flux
