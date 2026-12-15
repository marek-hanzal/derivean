// Cohesive exact 128-bit/256-bit rational interval algebra and root-mapping frame operations (370 lines).
#include "interval/fn/Intervals.hpp"
#include "interval/fn/ReadRootMapping.hpp"
#include "interval/schema/IntervalFrame.hpp"

#include <array>
#include <bit>
#include <limits>
#include <optional>

namespace derivean::simulation::interval {
namespace {

using Unsigned128 = time::Unsigned128;

// Fixed 256-bit unsigned integer (little-endian 64-bit limbs) for exact 128-bit rational arithmetic.
struct Unsigned256 {
    std::array<std::uint64_t, 4> words{0U, 0U, 0U, 0U};

    constexpr bool operator==(const Unsigned256&) const noexcept = default;

    constexpr auto operator<=>(const Unsigned256& other) const noexcept {
        for (int index = 3; index >= 0; --index) {
            if (words[static_cast<std::size_t>(index)] != other.words[static_cast<std::size_t>(index)]) {
                return words[static_cast<std::size_t>(index)] <=> other.words[static_cast<std::size_t>(index)];
            }
        }
        return std::strong_ordering::equal;
    }
};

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

[[nodiscard]] constexpr Unsigned256 multiply128To256(Unsigned128 first, Unsigned128 second) noexcept {
    const auto p00 = time::multiplyUnsigned64(first.low, second.low);
    const auto p01 = time::multiplyUnsigned64(first.low, second.high);
    const auto p10 = time::multiplyUnsigned64(first.high, second.low);
    const auto p11 = time::multiplyUnsigned64(first.high, second.high);
    Unsigned256 result{{p00.low, p00.high, 0U, 0U}};
    result = add256(result, {{0U, p01.low, p01.high, 0U}});
    result = add256(result, {{0U, p10.low, p10.high, 0U}});
    result = add256(result, {{0U, 0U, p11.low, p11.high}});
    return result;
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

[[nodiscard]] constexpr Unsigned256 gcd256(Unsigned256 first, Unsigned256 second) noexcept {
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
    const Unsigned256 divisor = gcd256(numerator, denominator);
    const Unsigned256 reducedTop = divide256(numerator, divisor);
    const Unsigned256 reducedBottom = divide256(denominator, divisor);
    if (!fitsIn128(reducedTop) || !fitsIn128(reducedBottom)) {
        return std::nullopt;
    }
    return IntervalFraction{to128(reducedTop), to128(reducedBottom)};
}

[[nodiscard]] std::expected<IntervalFraction, IntervalError> toFraction(LocalCoordinate coordinate) noexcept {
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

[[nodiscard]] std::optional<IntervalFraction> multiplyFractions(IntervalFraction first,
                                                                IntervalFraction second) noexcept {
    return reduce256(multiply128To256(first.numerator, second.numerator),
                     multiply128To256(first.denominator, second.denominator));
}

[[nodiscard]] std::optional<IntervalFraction> addFractions(IntervalFraction first, IntervalFraction second) noexcept {
    const Unsigned256 leftTerm = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 rightTerm = multiply128To256(second.numerator, first.denominator);
    const Unsigned256 denominator = multiply128To256(first.denominator, second.denominator);
    return reduce256(add256(leftTerm, rightTerm), denominator);
}

[[nodiscard]] std::optional<IntervalFraction> subtractFractions(IntervalFraction first,
                                                                IntervalFraction second) noexcept {
    const Unsigned256 leftTerm = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 rightTerm = multiply128To256(second.numerator, first.denominator);
    if (leftTerm < rightTerm) {
        return std::nullopt;
    }
    const Unsigned256 denominator = multiply128To256(first.denominator, second.denominator);
    return reduce256(subtract256(leftTerm, rightTerm), denominator);
}

[[nodiscard]] std::optional<IntervalFraction> divideFractions(IntervalFraction first,
                                                              IntervalFraction second) noexcept {
    if (second.numerator == Unsigned128{0U, 0U}) {
        return std::nullopt;
    }
    return reduce256(multiply128To256(first.numerator, second.denominator),
                     multiply128To256(first.denominator, second.numerator));
}

[[nodiscard]] int compareFractions(IntervalFraction first, IntervalFraction second) noexcept {
    const Unsigned256 left = multiply128To256(first.numerator, second.denominator);
    const Unsigned256 right = multiply128To256(second.numerator, first.denominator);
    if (left < right) {
        return -1;
    }
    return left == right ? 0 : 1;
}

[[nodiscard]] std::expected<IntervalFraction, IntervalError> rootCoordinate(const IntervalPosition& position) noexcept {
    if (!position.interval) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    const auto local = toFraction(position.coordinate);
    if (!local) {
        return std::unexpected(local.error());
    }
    const auto scaled = multiplyFractions(position.interval->root.width, *local);
    if (!scaled) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto combined = addFractions(position.interval->root.begin, *scaled);
    if (!combined) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return *combined;
}

} // namespace

std::partial_ordering operator<=>(LocalCoordinate left, LocalCoordinate right) {
    if (left.denominator == IntervalInteger{0U, 0U} || right.denominator == IntervalInteger{0U, 0U}) {
        return std::partial_ordering::unordered;
    }
    const Unsigned256 leftProduct = multiply128To256({left.numerator.lower, left.numerator.upper},
                                                     {right.denominator.lower, right.denominator.upper});
    const Unsigned256 rightProduct = multiply128To256({right.numerator.lower, right.numerator.upper},
                                                      {left.denominator.lower, left.denominator.upper});
    return leftProduct <=> rightProduct;
}

bool operator==(LocalCoordinate left, LocalCoordinate right) {
    return (left <=> right) == 0;
}

std::partial_ordering operator<=>(PositionIdentity left, PositionIdentity right) {
    if (left.rootIdentity != right.rootIdentity) {
        return std::partial_ordering::unordered;
    }
    return left.coordinate <=> right.coordinate;
}

Interval rootInterval(std::uint64_t identity) {
    return std::make_shared<const IntervalFrame>(IntervalBounds{identity, {}, {0U, 1U}, {1U, 1U}},
                                                 RootMapping{{{0U, 0U}, {1U, 0U}}, {{1U, 0U}, {1U, 0U}}});
}

std::shared_ptr<const RootMapping> readRootMapping(const Interval& interval) {
    if (!interval) {
        return {};
    }
    return {interval, &interval->root};
}

std::expected<IntervalBounds, IntervalError> intervalBounds(const Interval& interval) {
    if (!interval) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    return interval->bounds;
}

std::expected<Interval, IntervalError> subinterval(const Interval& parent, LocalCoordinate begin, LocalCoordinate end) {
    if (!parent) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    const auto first = toFraction(begin);
    if (!first) {
        return std::unexpected(first.error());
    }
    const auto last = toFraction(end);
    if (!last) {
        return std::unexpected(last.error());
    }
    if (compareFractions(*first, *last) >= 0) {
        return std::unexpected(IntervalError::EmptyOrReversedInterval);
    }
    const auto scaledBegin = multiplyFractions(parent->root.width, *first);
    const auto scaledEnd = multiplyFractions(parent->root.width, *last);
    if (!scaledBegin || !scaledEnd) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto rootBegin = addFractions(parent->root.begin, *scaledBegin);
    const auto rootEnd = addFractions(parent->root.begin, *scaledEnd);
    if (!rootBegin || !rootEnd) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto rootWidth = subtractFractions(*rootEnd, *rootBegin);
    if (!rootWidth) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return std::make_shared<const IntervalFrame>(IntervalBounds{parent->bounds.rootIdentity, parent, begin, end},
                                                 RootMapping{*rootBegin, *rootWidth});
}

std::expected<Interval, IntervalError> intervalPart(const Interval& parent, std::uint64_t index, std::uint64_t count) {
    if (count == 0U) {
        return std::unexpected(IntervalError::ZeroPartCount);
    }
    if (index >= count) {
        return std::unexpected(IntervalError::InvalidPartIndex);
    }
    return subinterval(parent, {index, count}, {index + 1U, count});
}

std::expected<IntervalPosition, IntervalError> bindPosition(const Interval& source, LocalCoordinate coordinate) {
    IntervalPosition position{source, coordinate};
    if (const auto root = rootCoordinate(position); !root) {
        return std::unexpected(root.error());
    }
    return position;
}

std::expected<PositionIdentity, IntervalError> positionIdentity(const IntervalPosition& position) {
    const auto root = rootCoordinate(position);
    if (!root) {
        return std::unexpected(root.error());
    }
    return PositionIdentity{position.interval->bounds.rootIdentity,
                            LocalCoordinate{IntervalInteger{root->numerator.low, root->numerator.high},
                                            IntervalInteger{root->denominator.low, root->denominator.high}}};
}

std::expected<IntervalPosition, IntervalError> transferPosition(const IntervalPosition& position,
                                                                const Interval& target) {
    if (!target || !position.interval) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    if (position.interval->bounds.rootIdentity != target->bounds.rootIdentity) {
        return std::unexpected(IntervalError::UnrelatedRoots);
    }
    const auto root = rootCoordinate(position);
    if (!root) {
        return std::unexpected(root.error());
    }
    if (compareFractions(*root, target->root.begin) < 0) {
        return std::unexpected(IntervalError::OutsideTarget);
    }
    const auto offset = subtractFractions(*root, target->root.begin);
    if (!offset) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    if (compareFractions(*offset, target->root.width) > 0) {
        return std::unexpected(IntervalError::OutsideTarget);
    }
    const auto coordinate = divideFractions(*offset, target->root.width);
    if (!coordinate) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return IntervalPosition{
        target, LocalCoordinate{IntervalInteger{coordinate->numerator.low, coordinate->numerator.high},
                                IntervalInteger{coordinate->denominator.low, coordinate->denominator.high}}};
}

} // namespace derivean::simulation::interval
