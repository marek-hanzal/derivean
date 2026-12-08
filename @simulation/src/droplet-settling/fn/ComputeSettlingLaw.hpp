#pragma once

#include "droplet-settling/schema/LiquidSettlingProperties.hpp"
#include "droplet-settling/schema/SettlingLaw.hpp"

namespace derivean::simulation::dropletSettling {

[[nodiscard]] SettlingLaw computeSettlingLaw(
    const LiquidSettlingProperties& properties,
    double gravityMetersPerSecondSquared
) noexcept;

} // namespace derivean::simulation::dropletSettling
