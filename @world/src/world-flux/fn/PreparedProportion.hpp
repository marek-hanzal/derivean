#pragma once

#include "world-flux/schema/PreparedProportion.hpp"

#include <bit>
#include <stdexcept>

namespace derivean::world::flux {

// Fixed denominator for a sequence of exact shares. With base B = 2^64
// and normalized D in [B²/2, B²), the reciprocal is floor((B³-1)/D)-B.
// Möller & Granlund (2011), Algorithm 6 and Theorem 3, docs/credits.md.
// Start with the reciprocal of the high word. Correct the product first
// for B times the low word and then for the remaining low-word product.
// All word arithmetic wraps modulo its width.
[[nodiscard]] inline PreparedProportion prepareProportion(UnsignedCount denominator) {
    if (denominator == 0) {
        throw std::invalid_argument("A proportional allocation requires a nonzero denominator");
    }
    const auto upper = static_cast<std::uint64_t>(denominator >> 64U);
    const auto shift = static_cast<unsigned>(upper == 0 ? 64 + std::countl_zero(static_cast<std::uint64_t>(denominator))
                                                        : std::countl_zero(upper));
    denominator <<= shift;
    const auto leading = static_cast<std::uint64_t>(denominator >> 64U);
    const auto trailing = static_cast<std::uint64_t>(denominator);
    auto reciprocal = static_cast<std::uint64_t>(~UnsignedCount{0} / leading);
    auto middle = reciprocal * leading + trailing;
    if (middle < trailing) {
        --reciprocal;
        if (middle >= leading) {
            --reciprocal;
            middle -= leading;
        }
        middle -= leading;
    }
    const auto product = static_cast<UnsignedCount>(reciprocal) * trailing;
    UnsignedCount remainder{};
    if (__builtin_add_overflow(static_cast<UnsignedCount>(middle) << 64U, product, &remainder)) {
        --reciprocal;
        if (remainder >= denominator) {
            --reciprocal;
        }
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
    // A positive complement makes the one-count tie adjustment safe.
    // Only an odd quotient rounds up when the two distances are equal.
    const auto complement = prepared.normalizedDenominator - remainder;
    if (remainder > complement - (quotient & 1U)) {
        ++quotient;
    }
    return static_cast<QuantityCount>(value < 0 ? UnsignedCount{0} - quotient : quotient);
}

} // namespace derivean::world::flux
