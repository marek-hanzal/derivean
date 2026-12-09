#pragma once

#include "droplet-settling/schema/LiquidSettlingProperties.hpp"
#include "phase-mobility/schema/MobileVolumes.hpp"
#include "radial-segregation/schema/RadialSettlingFace.hpp"

namespace derivean::simulation::phaseMobility {

// With both donors present, the rate uses the mobile area and the Courant bound uses full area and total volume.
// An immobile face needs no Courant constraint.
[[nodiscard]] radialSegregation::RadialSettlingFace computeMobileSettlingFlow(
    const dropletSettling::LiquidSettlingProperties& material, double faceRadiusMeters, double enclosedMassKilograms,
    MobileVolumes outer, MobileVolumes inner
) noexcept;

[[nodiscard]] double limitMobileTransferCubicMeters(
    double requestedInwardVolumeCubicMeters, MobileVolumes outer, MobileVolumes inner,
    double outerVolumeCubicMeters, double innerVolumeCubicMeters
) noexcept;

} // namespace derivean::simulation::phaseMobility
