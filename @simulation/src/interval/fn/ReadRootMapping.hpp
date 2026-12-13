#pragma once
#include "interval/schema/Interval.hpp"
#include "interval/schema/RootMapping.hpp"

namespace derivean::simulation::interval {
// Internal to simulation. An alias keeps the immutable frame alive without exposing its ancestry.
// An empty interval yields an empty handle.
[[nodiscard]] std::shared_ptr<const RootMapping> readRootMapping(const Interval& interval);
} // namespace derivean::simulation::interval
