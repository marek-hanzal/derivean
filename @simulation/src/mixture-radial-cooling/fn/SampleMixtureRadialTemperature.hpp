#pragma once

#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::simulation::mixtureRadialCooling {

[[nodiscard]] inline double sampleMixtureRadialTemperature(std::span<const MixtureCoolingShell> shells,
                                                           double surfaceTemperatureKelvin,
                                                           double depthMeters) noexcept {
    const auto inner = std::ranges::upper_bound(shells, depthMeters, {}, &MixtureCoolingShell::midpointDepthMeters);
    if (inner == shells.end()) {
        return shells.back().equilibrium.temperatureKelvin;
    }
    if (inner == shells.begin()) {
        return std::lerp(surfaceTemperatureKelvin, inner->equilibrium.temperatureKelvin,
                         depthMeters / inner->midpointDepthMeters);
    }
    const auto& outer = *(inner - 1);
    return std::lerp(outer.equilibrium.temperatureKelvin, inner->equilibrium.temperatureKelvin,
                     (depthMeters - outer.midpointDepthMeters) /
                         (inner->midpointDepthMeters - outer.midpointDepthMeters));
}

} // namespace derivean::simulation::mixtureRadialCooling
