#pragma once
#include "interval/schema/IntervalError.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "interval/schema/PositionIdentity.hpp"
#include <expected>

namespace derivean::simulation::interval {
[[nodiscard]] Interval rootInterval(std::uint64_t identity);
[[nodiscard]] std::expected<IntervalBounds, IntervalError> intervalBounds(const Interval& interval);
[[nodiscard]] std::expected<Interval, IntervalError> subinterval(const Interval& parent, LocalCoordinate begin,
                                                                 LocalCoordinate end);
[[nodiscard]] std::expected<Interval, IntervalError> intervalPart(const Interval& parent, std::uint64_t index,
                                                                  std::uint64_t count);

[[nodiscard]] std::expected<IntervalPosition, IntervalError> bindPosition(const Interval& source,
                                                                          LocalCoordinate coordinate);
[[nodiscard]] std::expected<PositionIdentity, IntervalError> positionIdentity(const IntervalPosition& position);
[[nodiscard]] std::expected<IntervalPosition, IntervalError> transferPosition(const IntervalPosition& position,
                                                                              const Interval& target);
} // namespace derivean::simulation::interval
