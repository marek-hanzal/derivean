#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"

#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"
#include <span>

namespace derivean::simulation::radialCooling {

// Depth of the first surface-connected crossing in a profile that warms inward.
[[nodiscard]] inline double findRadialThresholdDepthMeters(
    std::span<const RadialThermalShell> shells,
    double surfaceDropKelvin,
    double thresholdDropKelvin,
    double radiusMeters
) noexcept {
    return thermalProfile::findSurfaceConnectedThresholdDepthMeters(shells, surfaceDropKelvin, thresholdDropKelvin,
        radiusMeters, &RadialThermalShell::midpointDepthMeters, &RadialThermalShell::temperatureDropKelvin);
}

} // namespace derivean::simulation::radialCooling
