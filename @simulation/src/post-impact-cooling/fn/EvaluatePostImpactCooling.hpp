#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingState.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactCoolingState> evaluatePostImpactCooling(
    double elapsedSeconds, std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling,
    double emissivity = bareSurfaceEmissivity
);

} // namespace derivean::simulation::postImpact
