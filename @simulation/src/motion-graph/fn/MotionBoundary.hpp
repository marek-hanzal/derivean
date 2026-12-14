#pragma once
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::motion {
[[nodiscard]] double motionDuration(const time::ExactSeconds& duration);
[[nodiscard]] std::expected<interval::IntervalPosition, std::string> motionBoundary(
    const graph::CalculationContext& context, double retrySeconds);
} // namespace derivean::simulation::motion
