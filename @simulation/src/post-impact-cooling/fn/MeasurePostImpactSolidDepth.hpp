#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline double measurePostImpactSolidDepthMeters(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin) noexcept {
    using mixtureRadialCooling::MixtureCoolingShell;
    return thermalProfile::findSurfaceConnectedThresholdDepthMeters(shells, -surfaceTemperatureKelvin,
        -phaseChange::dryPeridotitePhaseChange.solidusKelvin, surfaceRadiusMeters, &MixtureCoolingShell::midpointDepthMeters,
        [](const MixtureCoolingShell& shell) { return -shell.equilibrium.temperatureKelvin; });
}

} // namespace derivean::simulation::postImpact
