#pragma once

#include "plane-couette-flow/schema/PlaneCouetteInput.hpp"
#include "plane-couette-flow/schema/PlaneCouetteResponse.hpp"

#include <optional>

namespace derivean::simulation::planeCouetteFlow {

// Steady Newtonian flow between no-slip planes with no pressure gradient. One wall is stationary.
[[nodiscard]] std::optional<PlaneCouetteResponse> evaluatePlaneCouetteFlow(PlaneCouetteInput input) noexcept;

} // namespace derivean::simulation::planeCouetteFlow
