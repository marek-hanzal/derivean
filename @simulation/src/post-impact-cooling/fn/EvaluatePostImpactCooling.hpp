#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingState.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

enum class MantleConvection { Disabled, Enabled };

[[nodiscard]] std::optional<PostImpactCoolingState> evaluatePostImpactCooling(
    double elapsedSeconds, std::uint32_t samplesPerDoubling = coolingSamplesPerDoubling,
    double emissivity = bareSurfaceEmissivity, MantleConvection convection = MantleConvection::Enabled
);

} // namespace derivean::simulation::postImpact
