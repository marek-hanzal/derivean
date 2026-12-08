#pragma once

#include "radial-cooling/schema/RadialThermalShell.hpp"

#include <cmath>
#include <span>

namespace derivean::simulation::radialCooling {

// Depth of the first surface-connected crossing in a profile that warms inward.
[[nodiscard]] inline double findRadialThresholdDepthMeters(
    std::span<const RadialThermalShell> shells,
    double surfaceDropKelvin,
    double thresholdDropKelvin,
    double radiusMeters
) noexcept {
    if (surfaceDropKelvin < thresholdDropKelvin) {
        return 0.0;
    }
    double outerDropKelvin = surfaceDropKelvin;
    double outerDepthMeters = 0.0;
    for (const auto& shell : shells) {
        if (shell.temperatureDropKelvin < thresholdDropKelvin) {
            return std::lerp(outerDepthMeters, shell.midpointDepthMeters,
                (outerDropKelvin - thresholdDropKelvin) / (outerDropKelvin - shell.temperatureDropKelvin));
        }
        outerDropKelvin = shell.temperatureDropKelvin;
        outerDepthMeters = shell.midpointDepthMeters;
    }
    return radiusMeters;
}

} // namespace derivean::simulation::radialCooling
