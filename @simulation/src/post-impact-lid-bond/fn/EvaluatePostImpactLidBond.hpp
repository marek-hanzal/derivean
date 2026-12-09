#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] LidBondReading evaluatePostImpactLidBond(const LidBondReading& previous,
    LidBondGeometry geometry, std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double ageSeconds);

} // namespace derivean::simulation::postImpact
