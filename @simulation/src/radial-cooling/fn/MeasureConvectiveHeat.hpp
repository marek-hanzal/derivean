#pragma once

#include "radial-cooling/schema/ConvectiveHeatReadings.hpp"
#include "radial-cooling/schema/RadialThermalShell.hpp"

#include <span>

namespace derivean::simulation::radialCooling {

[[nodiscard]] inline ConvectiveHeatReadings measureConvectiveHeat(
    std::span<const RadialThermalShell> shells, double radiusMeters
) noexcept {
    ConvectiveHeatReadings readings;
    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        const auto& outer = shells[shellIndex];
        const auto& inner = shells[shellIndex + 1U];
        const double radiusRatio = (radiusMeters - outer.inwardBoundaryDepthMeters) / radiusMeters;
        const double flux = outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin *
            (outer.temperatureDropKelvin - inner.temperatureDropKelvin) / (radiusRatio * radiusRatio);
        if (flux > readings.peakOutwardFluxWattsPerSquareMeter) {
            readings = {flux, outer.inwardBoundaryDepthMeters};
        }
    }
    return readings;
}

} // namespace derivean::simulation::radialCooling
