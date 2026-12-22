#include "interval/fn/Intervals.hpp"

#include "interval/fn/IntervalFractionArithmetic.hpp"
#include "interval/fn/ReadRootMapping.hpp"
#include "interval/schema/IntervalFrame.hpp"

#include <memory>

namespace derivean::simulation::interval {
namespace {

[[nodiscard]] std::expected<IntervalFraction, IntervalError> rootCoordinate(const IntervalPosition& position) noexcept {
    if (!position.interval) {
        return std::unexpected(IntervalError::MissingInterval);
    }
    const auto local = detail::toFraction(position.coordinate);
    if (!local) {
        return std::unexpected(local.error());
    }
    const auto scaled = detail::multiplyFractions(position.interval->root.width, *local);
    if (!scaled) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto combined = detail::addFractions(position.interval->root.begin, *scaled);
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
    const detail::Unsigned256 leftProduct = detail::multiply128To256(
        {left.numerator.lower, left.numerator.upper}, {right.denominator.lower, right.denominator.upper});
    const detail::Unsigned256 rightProduct = detail::multiply128To256({right.numerator.lower, right.numerator.upper},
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
    const auto first = detail::toFraction(begin);
    if (!first) {
        return std::unexpected(first.error());
    }
    const auto last = detail::toFraction(end);
    if (!last) {
        return std::unexpected(last.error());
    }
    if (detail::compareFractions(*first, *last) >= 0) {
        return std::unexpected(IntervalError::EmptyOrReversedInterval);
    }
    const auto scaledBegin = detail::multiplyFractions(parent->root.width, *first);
    const auto scaledEnd = detail::multiplyFractions(parent->root.width, *last);
    if (!scaledBegin || !scaledEnd) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto rootBegin = detail::addFractions(parent->root.begin, *scaledBegin);
    const auto rootEnd = detail::addFractions(parent->root.begin, *scaledEnd);
    if (!rootBegin || !rootEnd) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    const auto rootWidth = detail::subtractFractions(*rootEnd, *rootBegin);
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
    if (detail::compareFractions(*root, target->root.begin) < 0) {
        return std::unexpected(IntervalError::OutsideTarget);
    }
    const auto offset = detail::subtractFractions(*root, target->root.begin);
    if (!offset) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    if (detail::compareFractions(*offset, target->root.width) > 0) {
        return std::unexpected(IntervalError::OutsideTarget);
    }
    const auto coordinate = detail::divideFractions(*offset, target->root.width);
    if (!coordinate) {
        return std::unexpected(IntervalError::RangeExhausted);
    }
    return IntervalPosition{
        target, LocalCoordinate{IntervalInteger{coordinate->numerator.low, coordinate->numerator.high},
                                IntervalInteger{coordinate->denominator.low, coordinate->denominator.high}}};
}

} // namespace derivean::simulation::interval
