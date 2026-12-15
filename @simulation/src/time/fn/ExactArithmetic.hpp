#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::simulation::time {

struct Unsigned128 {
    std::uint64_t low = 0U;
    std::uint64_t high = 0U;

    constexpr bool operator==(const Unsigned128&) const noexcept = default;

    constexpr auto operator<=>(const Unsigned128& other) const noexcept {
        if (high != other.high) {
            return high <=> other.high;
        }
        return low <=> other.low;
    }
};

[[nodiscard]] constexpr Unsigned128 addUnsigned128(Unsigned128 first, Unsigned128 second) noexcept {
    const std::uint64_t low = first.low + second.low;
    const std::uint64_t carry = low < first.low ? 1U : 0U;
    return {low, first.high + second.high + carry};
}

[[nodiscard]] constexpr Unsigned128 subtractUnsigned128(Unsigned128 first, Unsigned128 second) noexcept {
    const std::uint64_t borrow = first.low < second.low ? 1U : 0U;
    return {first.low - second.low, first.high - second.high - borrow};
}

[[nodiscard]] constexpr Unsigned128 multiplyUnsigned64(std::uint64_t first, std::uint64_t second) noexcept {
    const std::uint64_t firstLow = first & 0xFFFFFFFFULL;
    const std::uint64_t firstHigh = first >> 32U;
    const std::uint64_t secondLow = second & 0xFFFFFFFFULL;
    const std::uint64_t secondHigh = second >> 32U;

    const std::uint64_t lowProduct = firstLow * secondLow;
    const std::uint64_t crossFirst = firstHigh * secondLow;
    const std::uint64_t crossSecond = firstLow * secondHigh;
    const std::uint64_t highProduct = firstHigh * secondHigh;

    const std::uint64_t middle = (lowProduct >> 32U) + (crossFirst & 0xFFFFFFFFULL) + (crossSecond & 0xFFFFFFFFULL);
    const std::uint64_t low = (lowProduct & 0xFFFFFFFFULL) | (middle << 32U);
    const std::uint64_t high = highProduct + (crossFirst >> 32U) + (crossSecond >> 32U) + (middle >> 32U);
    return {low, high};
}

// Divides a 128-bit unsigned integer by a non-zero 64-bit divisor, returning {quotient, remainder}.
// Caller ensures dividend.high < divisor so quotient fits in 64 bits.
[[nodiscard]] constexpr std::pair<std::uint64_t, std::uint64_t> divideUnsigned128By64(Unsigned128 dividend,
                                                                                      std::uint64_t divisor) noexcept {
    std::uint64_t quotient = 0U;
    std::uint64_t remainder = dividend.high;
    for (int bit = 63; bit >= 0; --bit) {
        const bool carryOut = (remainder & (std::uint64_t{1} << 63U)) != 0U;
        remainder = (remainder << 1U) | ((dividend.low >> static_cast<unsigned>(bit)) & 1U);
        if (carryOut || remainder >= divisor) {
            remainder -= divisor;
            quotient |= (std::uint64_t{1} << static_cast<unsigned>(bit));
        }
    }
    return {quotient, remainder};
}

// Computes exact quotient and remainder of (first * second) / divisor when quotient fits in 64 bits.
[[nodiscard]] constexpr bool multiplyDivideUnsigned64(std::uint64_t first, std::uint64_t second, std::uint64_t divisor,
                                                      std::uint64_t& quotientOut,
                                                      std::uint64_t& remainderOut) noexcept {
    if (divisor == 0U) {
        return false;
    }
    const Unsigned128 product = multiplyUnsigned64(first, second);
    if (product.high >= divisor) {
        return false;
    }
    const auto [quotient, remainder] = divideUnsigned128By64(product, divisor);
    quotientOut = quotient;
    remainderOut = remainder;
    return true;
}

} // namespace derivean::simulation::time
