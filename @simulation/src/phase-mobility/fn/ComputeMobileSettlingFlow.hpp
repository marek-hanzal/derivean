#pragma once

#include "droplet-settling/schema/LiquidSettlingProperties.hpp"
#include "phase-mobility/schema/MobileVolumes.hpp"
#include "radial-segregation/schema/RadialSettlingFace.hpp"

namespace derivean::simulation::phaseMobility {

[[nodiscard]] radialSegregation::RadialSettlingFace computeMobileSettlingFlow(
    const dropletSettling::LiquidSettlingProperties& material, double faceRadiusMeters, double enclosedMassKilograms,
    MobileVolumes outer, MobileVolumes inner
) noexcept;

[[nodiscard]] double limitMobileTransferCubicMeters(
    double requestedInwardVolumeCubicMeters, MobileVolumes outer, MobileVolumes inner,
    double outerVolumeCubicMeters, double innerVolumeCubicMeters
) noexcept;

} // namespace derivean::simulation::phaseMobility
