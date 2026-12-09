#pragma once

#include "droplet-settling/schema/LiquidSettlingProperties.hpp"
#include "radial-segregation/schema/RadialSettlingFace.hpp"

namespace derivean::simulation::radialSegregation {

[[nodiscard]] RadialSettlingFace computeRadialSettlingFace(
    const dropletSettling::LiquidSettlingProperties& material, double radiusMeters, double enclosedMassKilograms,
    double outerVolumeFraction, double innerVolumeFraction
) noexcept;

} // namespace derivean::simulation::radialSegregation
