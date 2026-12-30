#pragma once

#include "time/fn/ExactArithmetic.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>

namespace derivean::simulation::time {

// Exact physical seconds combining signed 64-bit integer seconds (covering > 292 billion years)
// with a normalized rational fractional part in [0, 1). Zero heap allocations, zero multiprecision.
struct ExactSeconds {
    std::int64_t wholeSeconds = 0;
    std::uint64_t fractionalNumerator = 0U;
    std::uint64_t fractionalDenominator = 1U;

    constexpr ExactSeconds() noexcept = default;

    constexpr ExactSeconds(std::int64_t seconds) noexcept : wholeSeconds(seconds) {
    }

    constexpr ExactSeconds(int seconds) noexcept : wholeSeconds(seconds) {
    }

    constexpr ExactSeconds(std::uint64_t seconds) noexcept : wholeSeconds(static_cast<std::int64_t>(seconds)) {
    }

    constexpr ExactSeconds(std::uint64_t numerator, std::uint64_t denominator) noexcept {
        if (denominator == 0U) {
            wholeSeconds = 0;
            fractionalNumerator = 0U;
            fractionalDenominator = 1U;
            return;
        }
        wholeSeconds = static_cast<std::int64_t>(numerator / denominator);
        const std::uint64_t remainder = numerator % denominator;
        if (remainder == 0U) {
            fractionalNumerator = 0U;
            fractionalDenominator = 1U;
        } else {
            const std::uint64_t divisor = std::gcd(remainder, denominator);
            fractionalNumerator = remainder / divisor;
            fractionalDenominator = denominator / divisor;
        }
    }

    [[nodiscard]] static constexpr ExactSeconds fromNormalized(std::int64_t whole, std::uint64_t numerator,
                                                               std::uint64_t denominator) noexcept {
        ExactSeconds result{};
        if (denominator == 0U) {
            return result;
        }
        result.wholeSeconds = whole + static_cast<std::int64_t>(numerator / denominator);
        const std::uint64_t remainder = numerator % denominator;
        if (remainder == 0U) {
            result.fractionalNumerator = 0U;
            result.fractionalDenominator = 1U;
        } else {
            const std::uint64_t divisor = std::gcd(remainder, denominator);
            result.fractionalNumerator = remainder / divisor;
            result.fractionalDenominator = denominator / divisor;
        }
        return result;
    }

    [[nodiscard]] static constexpr ExactSeconds fromProductRatio(std::uint64_t first, std::uint64_t second,
                                                                 std::uint64_t denominator) noexcept {
        std::uint64_t quotient = 0U;
        std::uint64_t remainder = 0U;
        if (!multiplyDivideUnsigned64(first, second, denominator, quotient, remainder)) {
            return ExactSeconds{};
        }
        return fromNormalized(static_cast<std::int64_t>(quotient), remainder, denominator);
    }

    [[nodiscard]] constexpr double toDouble() const noexcept {
        return static_cast<double>(wholeSeconds) +
               static_cast<double>(fractionalNumerator) / static_cast<double>(fractionalDenominator);
    }

    // Preserves full sub-second precision even at 4.568 Gyr by splitting integer seconds on an exact binary boundary.
    [[nodiscard]] constexpr SimulationClock toSimulationClock() const noexcept {
        const auto unsignedSeconds = static_cast<std::uint64_t>(wholeSeconds);
        const auto maskedHigh = static_cast<std::int64_t>(unsignedSeconds & ~std::uint64_t{0xFFFFFFFFULL});
        const double epochPart = static_cast<double>(maskedHigh);
        const double localPart = static_cast<double>(wholeSeconds - maskedHigh) +
                                 static_cast<double>(fractionalNumerator) / static_cast<double>(fractionalDenominator);
        return SimulationClock{epochPart, localPart};
    }

    [[nodiscard]] std::string str() const {
        if (fractionalNumerator == 0U) {
            return std::to_string(wholeSeconds);
        }
        if (wholeSeconds == 0) {
            return std::to_string(fractionalNumerator) + "/" + std::to_string(fractionalDenominator);
        }
        if (wholeSeconds > 0) {
            const auto product = multiplyUnsigned64(static_cast<std::uint64_t>(wholeSeconds), fractionalDenominator);
            const auto total = addUnsigned128(product, {fractionalNumerator, 0U});
            if (total.high == 0U) {
                return std::to_string(total.low) + "/" + std::to_string(fractionalDenominator);
            }
            std::string decimalDigits;
            Unsigned128 current = total;
            while (current.high != 0U || current.low != 0U) {
                std::uint64_t remainder = 0U;
                const std::uint64_t highQuotient = current.high / 10U;
                remainder = current.high % 10U;
                std::uint64_t lowQuotient = 0U;
                for (int shift = 63; shift >= 0; --shift) {
                    remainder = (remainder << 1U) | ((current.low >> static_cast<unsigned>(shift)) & 1U);
                    if (remainder >= 10U) {
                        remainder -= 10U;
                        lowQuotient |= (std::uint64_t{1U} << static_cast<unsigned>(shift));
                    }
                }
                decimalDigits.push_back(static_cast<char>('0' + remainder));
                current = {lowQuotient, highQuotient};
            }
            std::reverse(decimalDigits.begin(), decimalDigits.end());
            return decimalDigits + "/" + std::to_string(fractionalDenominator);
        }
        return std::to_string(wholeSeconds) + "+" + std::to_string(fractionalNumerator) + "/" +
               std::to_string(fractionalDenominator);
    }

    constexpr bool operator==(const ExactSeconds&) const noexcept = default;

    constexpr std::strong_ordering operator<=>(const ExactSeconds& other) const noexcept {
        if (wholeSeconds != other.wholeSeconds) {
            return wholeSeconds <=> other.wholeSeconds;
        }
        const auto left = multiplyUnsigned64(fractionalNumerator, other.fractionalDenominator);
        const auto right = multiplyUnsigned64(other.fractionalNumerator, fractionalDenominator);
        return left <=> right;
    }
};

[[nodiscard]] inline ExactSeconds operator+(const ExactSeconds& left, const ExactSeconds& right) noexcept {
    const std::int64_t baseWhole = left.wholeSeconds + right.wholeSeconds;
    if (left.fractionalNumerator == 0U) {
        return ExactSeconds::fromNormalized(baseWhole, right.fractionalNumerator, right.fractionalDenominator);
    }
    if (right.fractionalNumerator == 0U) {
        return ExactSeconds::fromNormalized(baseWhole, left.fractionalNumerator, left.fractionalDenominator);
    }
    const std::uint64_t common = std::gcd(left.fractionalDenominator, right.fractionalDenominator);
    const std::uint64_t leftScale = right.fractionalDenominator / common;
    const std::uint64_t rightScale = left.fractionalDenominator / common;
    const auto denominatorProduct = multiplyUnsigned64(left.fractionalDenominator, leftScale);
    if (denominatorProduct.high == 0U) {
        const auto leftTerm = multiplyUnsigned64(left.fractionalNumerator, leftScale);
        const auto rightTerm = multiplyUnsigned64(right.fractionalNumerator, rightScale);
        const auto sum = addUnsigned128(leftTerm, rightTerm);
        const auto [carry, remainder] = divideUnsigned128By64(sum, denominatorProduct.low);
        return ExactSeconds::fromNormalized(baseWhole + static_cast<std::int64_t>(carry), remainder,
                                            denominatorProduct.low);
    }
    // Fallback to nanosecond quantization only if combined denominator exceeds 64 bits.
    constexpr std::uint64_t nanosecondsPerSecond = 1'000'000'000ULL;
    const double sumFraction =
        static_cast<double>(left.fractionalNumerator) / static_cast<double>(left.fractionalDenominator) +
        static_cast<double>(right.fractionalNumerator) / static_cast<double>(right.fractionalDenominator);
    const auto wholeCarry = static_cast<std::int64_t>(std::floor(sumFraction));
    const auto nanos = static_cast<std::uint64_t>(
        std::llround((sumFraction - static_cast<double>(wholeCarry)) * nanosecondsPerSecond));
    return ExactSeconds::fromNormalized(baseWhole + wholeCarry, nanos, nanosecondsPerSecond);
}

[[nodiscard]] inline ExactSeconds operator-(const ExactSeconds& left, const ExactSeconds& right) noexcept {
    if (right.fractionalNumerator == 0U) {
        return ExactSeconds::fromNormalized(left.wholeSeconds - right.wholeSeconds, left.fractionalNumerator,
                                            left.fractionalDenominator);
    }
    const ExactSeconds negatedRight = ExactSeconds::fromNormalized(
        -right.wholeSeconds - 1, right.fractionalDenominator - right.fractionalNumerator, right.fractionalDenominator);
    return left + negatedRight;
}

[[nodiscard]] inline ExactSeconds scaleExactSecondsByFraction(const ExactSeconds& duration, std::uint64_t numerator,
                                                              std::uint64_t denominator) noexcept {
    if (denominator == 0U || numerator == 0U) {
        return ExactSeconds{0};
    }
    if (numerator == denominator) {
        return duration;
    }
    const std::uint64_t wholePart = duration.wholeSeconds >= 0 ? static_cast<std::uint64_t>(duration.wholeSeconds) : 0U;
    const ExactSeconds scaledWhole = ExactSeconds::fromProductRatio(wholePart, numerator, denominator);
    if (duration.fractionalNumerator == 0U) {
        return scaledWhole;
    }
    const std::uint64_t crossFirst = std::gcd(duration.fractionalNumerator, denominator);
    const std::uint64_t crossSecond = std::gcd(numerator, duration.fractionalDenominator);
    const auto numeratorProduct =
        multiplyUnsigned64(duration.fractionalNumerator / crossFirst, numerator / crossSecond);
    const auto denominatorProduct =
        multiplyUnsigned64(duration.fractionalDenominator / crossSecond, denominator / crossFirst);
    if (numeratorProduct.high == 0U && denominatorProduct.high == 0U) {
        return scaledWhole + ExactSeconds{numeratorProduct.low, denominatorProduct.low};
    }
    constexpr std::uint64_t scale = 1'000'000'000ULL;
    const double scaledFraction =
        (static_cast<double>(duration.fractionalNumerator) / static_cast<double>(duration.fractionalDenominator)) *
        (static_cast<double>(numerator) / static_cast<double>(denominator));
    const auto nanos = static_cast<std::uint64_t>(std::llround(scaledFraction * static_cast<double>(scale)));
    return scaledWhole + ExactSeconds{nanos, scale};
}

[[nodiscard]] inline ExactSeconds operator/(const ExactSeconds& value, std::uint64_t divisor) noexcept {
    return scaleExactSecondsByFraction(value, 1U, divisor);
}

} // namespace derivean::simulation::time
