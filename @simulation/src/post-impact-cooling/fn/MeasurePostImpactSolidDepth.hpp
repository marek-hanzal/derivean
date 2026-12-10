#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-pressure-phase/fn/ReadPostImpactSilicatePhase.hpp"
#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <algorithm>
#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline double measurePostImpactSolidDepthMeters(
    std::span<const mixtureRadialCooling::MixtureCoolingShell> shells, double surfaceTemperatureKelvin) noexcept {
    using mixtureRadialCooling::MixtureCoolingShell;
    if (!shells.empty() && shells.front().localEnthalpyTable) {
        constexpr double mantleDepth = surfaceRadiusMeters - coreRadiusMeters;
        const auto limit = std::ranges::lower_bound(shells, mantleDepth, {}, &MixtureCoolingShell::midpointDepthMeters);
        const auto mantle = std::span(shells.begin(), limit);
        return thermalProfile::findSurfaceConnectedThresholdDepthMeters(
            mantle, readPostImpactSilicatePhase(shells.front()).solidusKelvin - surfaceTemperatureKelvin, 0.0,
            mantleDepth, &MixtureCoolingShell::midpointDepthMeters, [](const MixtureCoolingShell& shell) {
                return readPostImpactSilicatePhase(shell).solidusKelvin - shell.equilibrium.temperatureKelvin;
            });
    }
    return thermalProfile::findSurfaceConnectedThresholdDepthMeters(
        shells, -surfaceTemperatureKelvin, -phaseChange::dryPeridotitePhaseChange.solidusKelvin, surfaceRadiusMeters,
        &MixtureCoolingShell::midpointDepthMeters, [](const MixtureCoolingShell& shell) {
            return -shell.equilibrium.temperatureKelvin;
        });
}

} // namespace derivean::simulation::postImpact
