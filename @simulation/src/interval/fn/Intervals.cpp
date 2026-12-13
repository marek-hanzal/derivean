#include "interval/fn/Intervals.hpp"
#include "interval/fn/ReadRootMapping.hpp"
#include "interval/schema/IntervalFrame.hpp"
#include <limits>

namespace derivean::simulation::interval {
namespace {
// Boost.Multiprecision (credits.md). Only reduced, observable coordinates have a 128-bit limit.
using Integer = boost::multiprecision::cpp_int;
using Fraction = boost::multiprecision::cpp_rational;

Integer expand(IntervalInteger value) {
    return (Integer(value.upper) << 64) + value.lower;
}

IntervalInteger words(const Integer& value) {
    constexpr auto mask = std::numeric_limits<std::uint64_t>::max();
    return {static_cast<std::uint64_t>(value & mask), static_cast<std::uint64_t>(value >> 64)};
}

std::expected<Fraction, IntervalError> fraction(LocalCoordinate coordinate) {
    if (coordinate.denominator == IntervalInteger{0}) {
        return std::unexpected(IntervalError::ZeroDenominator);
    }
    const auto numerator = expand(coordinate.numerator);
    const auto denominator = expand(coordinate.denominator);
    if (numerator > denominator) {
        return std::unexpected(IntervalError::CoordinateOutsideInterval);
    }
    return Fraction(numerator, denominator);
}

bool fits(const Fraction& value) {
    // All callers have established 0 <= value <= 1, so the denominator bounds the numerator too.
    return boost::multiprecision::msb(denominator(value)) < 128;
}

LocalCoordinate coordinateOf(const Fraction& value) {
    return LocalCoordinate{words(numerator(value)), words(denominator(value))};
}

std::expected<Fraction, IntervalError> rootCoordinate(const IntervalPosition& position) {
    if (!position.interval) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    const auto local = fraction(position.coordinate);
    if (!local) {
        return std::unexpected(local.error());
    }
    Fraction result = position.interval->root.begin + position.interval->root.width * *local;
    if (!fits(result)) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return result;
}
} // namespace

std::partial_ordering operator<=>(LocalCoordinate left, LocalCoordinate right) {
    if (left.denominator == IntervalInteger{0} || right.denominator == IntervalInteger{0}) {
        return std::partial_ordering::unordered;
    }
    const Integer leftProduct = expand(left.numerator) * expand(right.denominator);
    const Integer rightProduct = expand(right.numerator) * expand(left.denominator);
    return leftProduct.compare(rightProduct) <=> 0;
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
    return std::make_shared<const IntervalFrame>(IntervalBounds{identity, {}, {0, 1}, {1, 1}}, RootMapping{0, 1});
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
    const auto first = fraction(begin);
    if (!first) {
        return std::unexpected(first.error());
    }
    const auto last = fraction(end);
    if (!last) {
        return std::unexpected(last.error());
    }
    if (*first >= *last) {
        return std::unexpected(IntervalError::EmptyOrReversedInterval);
    }
    const Fraction rootBegin = parent->root.begin + parent->root.width * *first;
    const Fraction rootEnd = parent->root.begin + parent->root.width * *last;
    if (!fits(rootBegin) || !fits(rootEnd)) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return std::make_shared<const IntervalFrame>(IntervalBounds{parent->bounds.rootIdentity, parent, begin, end},
                                                 RootMapping{rootBegin, rootEnd - rootBegin});
}

std::expected<Interval, IntervalError> intervalPart(const Interval& parent, std::uint64_t index, std::uint64_t count) {
    if (count == 0) {
        return std::unexpected(IntervalError::ZeroPartCount);
    }
    if (index >= count) {
        return std::unexpected(IntervalError::InvalidPartIndex);
    }
    return subinterval(parent, {index, count}, {index + 1, count});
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
    return PositionIdentity{position.interval->bounds.rootIdentity, coordinateOf(*root)};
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
    const Fraction offset = *root - target->root.begin;
    if (offset < 0 || offset > target->root.width) {
        return std::unexpected(IntervalError::OutsideTarget);
    }
    const Fraction coordinate = offset / target->root.width;
    if (!fits(coordinate)) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return IntervalPosition{target, coordinateOf(coordinate)};
}
} // namespace derivean::simulation::interval
