#pragma once

#include "post-impact-initial-state/schema/PostImpactShellState.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

// Sample the initial hydrostatic reference. The boundary sample belongs to the mantle.
[[nodiscard]] std::optional<PostImpactShellState> samplePostImpactState(double depthBelowMantleSurfaceMeters) noexcept;

} // namespace derivean::simulation::postImpact
