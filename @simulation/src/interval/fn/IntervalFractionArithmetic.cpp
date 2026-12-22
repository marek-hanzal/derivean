#include "interval/fn/IntervalFractionArithmetic.hpp"

#include <utility>

namespace derivean::simulation::interval::detail {
namespace {

using Unsigned128 = time::Unsigned128;

[[nodiscard]] constexpr bool isZero(const Unsigned256& value) noexcept {
    return (value.words[0] | value.words[1] | value.words[2] | value.words[3]) == 0U;
}

[[nodiscard]] constexpr bool fitsIn128(const Unsigned256& value) noexcept {
    return value.words[2] == 0U && value.words[3] == 0U;
}

[[nodiscard]] constexpr Unsigned256 from128(Unsigned128 value) noexcept {
    return {{value.low, value.high, 0U, 0U}};
}

[[nodiscard]] constexpr Unsigned128 to128(const Unsigned256& value) noexcept {
    return {value.words[0], value.words[1]};
}

[[nodiscard]] constexpr Unsigned256 add256(const Unsigned256& first, const Unsigned256& second) noexcept {
    Unsigned256 result{};
    std::uint64_t carry = 0U;
    for (std::size_t index = 0U; index < 4U; ++index) {
        const std::uint64_t sum = first.words[index] + second.words[index];
        const std::uint64_t carryFirst = sum < first.words[index] ? 1U : 0U;
        const std::uint64_t total = sum + carry;
        const std::uint64_t carrySecond = total < sum ? 1U : 0U;
        result.words[index] = total;
        carry = carryFirst + carrySecond;
    }
    return result;
}

[[nodiscard]] constexpr Unsigned256 subtract256(const Unsigned256& first, const Unsigned256& second) noexcept {
    Unsigned256 result{};
    std::uint64_t borrow = 0U;
    for (std::size_t index = 0U; index < 4U; ++index) {
        const std::uint64_t difference = first.words[index] - second.words[index];
        const std::uint64_t borrowFirst = first.words[index] < second.words[index] ? 1U : 0U;
        const std::uint64_t total = difference - borrow;
        const std::uint64_t borrowSecond = difference < borrow ? 1U : 0U;
        result.words[index] = total;
        borrow = borrowFirst + borrowSecond;
    }
    return result;
}

[[nodiscard]] constexpr Unsigned256 shiftRightOne(const Unsigned256& value) noexcept {
    return {{(value.words[0] >> 1U) | (value.words[1] << 63U), (value.words[1] >> 1U) | (value.words[2] << 63U),
             (value.words[2] >> 1U) | (value.words[3] << 63U), value.words[3] >> 1U}};
}

[[nodiscard]] constexpr Unsigned256 shiftLeftOne(const Unsigned256& value) noexcept {
    return {{value.words[0] << 1U, (value.words[1] << 1U) | (value.words[0] >> 63U),
             (value.words[2] << 1U) | (value.words[1] >> 63U), (value.words[3] << 1U) | (value.words[2] >> 63U)}};
}

[[nodiscard]] constexpr Unsigned256 divide256(Unsigned256 dividend, const Unsigned256& divisor) noexcept {
    Unsigned256 quotient{};
    Unsigned256 remainder{};
    for (int bit = 255; bit >= 0; --bit) {
        remainder = shiftLeftOne(remainder);
        const std::size_t wordIndex = static_cast<std::size_t>(bit / 64);
        const unsigned bitIndex = static_cast<unsigned>(bit % 64);
        remainder.words[0] |= (dividend.words[wordIndex] >> bitIndex) & 1U;
        if (remainder >= divisor) {
            remainder = subtract256(remainder, divisor);
            quotient.words[wordIndex] |= (std::uint64_t{1} << bitIndex);
        }
    }
    return quotient;
}

[[nodiscard]] constexpr Unsigned256 greatestCommonDivisor256(Unsigned256 first, Unsigned256 second) noexcept {
    if (isZero(first)) {
        return second;
    }
    if (isZero(second)) {
        return first;
    }
    unsigned shift = 0U;
    while (((first.words[0] | second.words[0]) & 1U) == 0U) {
        first = shiftRightOne(first);
        second = shiftRightOne(second);
        ++shift;
    }
    while ((first.words[0] & 1U) == 0U) {
        first = shiftRightOne(first);
    }
    while (!isZero(second)) {
        while ((second.words[0] & 1U) == 0U) {
            second = shiftRightOne(second);
        }
        if (first > second) {
            std::swap(first, second);
        }
        second = subtract256(second, first);
    }
    for (unsigned step = 0U; step < shift; ++step) {
        first = shiftLeftOne(first);
    }
    return first;
}

[[nodiscard]] std::optional<IntervalFraction> reduce256(const Unsigned256& numerator,
                                                        const Unsigned256& denominator) noexcept {
    if (isZero(denominator) || numerator > denominator) {
        return std::nullopt;
    }
    if (isZero(numerator)) {
        return IntervalFraction{{0U, 0U}, {1U, 0U}};
    }
    const Unsigned256 divisor = greatestCommonDivisor256(numerator, denominator);
    const Unsigned256 reducedTop = divide256(numerator, divisor);
    const Unsigned256 reducedBottom = divide256(denominator, divisor);
    if (!fitsIn128(reducedTop) || !fitsIn128(reducedBottom)) {
        return std::nullopt;
    }
    return IntervalFraction{to128(reducedTop), to128(reducedBottom)};
}

} // namespace

Unsigned256 multiply128To256(time::Unsigned128 first, time::Unsigned128 second) noexcept {
    const auto lowLowProduct = time::multiplyUnsigned64(first.low, second.low);
    const auto lowHighProduct = time::multiplyUnsigned64(first.low, second.high);
    const auto highLowProduct = time::multiplyUnsigned64(first.high, second.low);
    const auto highHighProduct = time::multiplyUnsigned64(first.high, second.high);
    Unsigned256 result{{lowLowProduct.low, lowLowProduct.high, 0U, 0U}};
    result = add256(result, {{0U, lowHighProduct.low, lowHighProduct.high, 0U}});
    result = add256(result, {{0U, highLowProduct.low, highLowProduct.high, 0U}});
    result = add256(result, {{0U, 0U, highHighProduct.low, highHighProduct.high}});
    return result;
}

std::expected<IntervalFraction, IntervalError> toFraction(LocalCoordinate coordinate) noexcept {
    if (coordinate.denominator == IntervalInteger{0U, 0U}) {
        return std::unexpected(IntervalError::ZeroDenominator);
    }
    const Unsigned128 top{coordinate.numerator.lower, coordinate.numerator.upper};
    const Unsigned128 bottom{coordinate.denominator.lower, coordinate.denominator.upper};
    if (top > bottom) {
        return std::unexpected(IntervalError::CoordinateOutsideInterval);
    }
    return *reduce256(from128(top), from128(bottom));
}

std::optional<IntervalFraction> multiplyFractions(IntervalFraction first, IntervalFraction second) noexcept {
    return reduce256(multiply128To256(first.numerator, second.numerator),
                     multiply128To256(first.denominator, second.denominator));
}

std::optional<IntervalFraction> addFractions(IntervalFraction first, IntervalFraction second) noexcept {
    const Unsigned256 leftTerm = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 rightTerm = multiply128To256(second.numerator, first.denominator);
    const Unsigned256 denominator = multiply128To256(first.denominator, second.denominator);
    return reduce256(add256(leftTerm, rightTerm), denominator);
}

std::optional<IntervalFraction> subtractFractions(IntervalFraction first, IntervalFraction second) noexcept {
    const Unsigned256 leftTerm = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 rightTerm = multiply128To256(second.numerator, first.denominator);
    if (leftTerm < rightTerm) {
        return std::nullopt;
    }
    const Unsigned256 denominator = multiply128To256(first.denominator, second.denominator);
    return reduce256(subtract256(leftTerm, rightTerm), denominator);
}

std::optional<IntervalFraction> divideFractions(IntervalFraction first, IntervalFraction second) noexcept {
    if (second.numerator == Unsigned128{0U, 0U}) {
        return std::nullopt;
    }
    return reduce256(multiply128To256(first.numerator, second.denominator),
                     multiply128To256(first.denominator, second.numerator));
}

int compareFractions(IntervalFraction first, IntervalFraction second) noexcept {
    const Unsigned256 left = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 right = multiply128To256(second.numerator, first.denominator);
    if (left < right) {
        return -1;
    }
    return left == right ? 0 : 1;
}

} // namespace derivean::simulation::interval::detail
