#pragma once

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"

#include <algorithm>
#include <cstdint>
#include <optional>

namespace derivean::engine::surfaceSession {

// Builds the deterministic astronomical and solar-eclipse context required by Day-Time seasonal and diurnal
// temperature evaluation for any active 3D surface session or inspection query.
[[nodiscard]] inline surfaceThermalCycle::SurfaceThermalCycleContext buildSurfaceThermalCycleContext(
    const simulation::time::SampleTime& sampleTime, double localElapsedSeconds,
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, std::uint64_t astronomySeed,
    std::optional<double> cloudCoverFractionOverride = std::nullopt,
    std::optional<double> surfaceSolarTransmittanceOverride = std::nullopt,
    simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        simulation::astronomy::makeInitialOrbitConfiguration()) noexcept {
    const auto skyObservation =
        evaluatePlanetSkyObservation(sampleTime, {}, true, false, localElapsedSeconds, explorer, relief,
                                     planetRadiusMeters, astronomySeed, orbitConfiguration);
    return surfaceThermalCycle::SurfaceThermalCycleContext{
        .astronomy = skyObservation.sky.planet,
        .orbitalPeriodSeconds = orbitConfiguration.orbitalPeriodSeconds,
        .solarEclipseVisibleFraction =
            std::clamp(1.0 - skyObservation.solarEclipse.obscuredSolarDiscFraction, 0.0, 1.0),
        .cloudCoverFractionOverride = cloudCoverFractionOverride,
        .surfaceSolarTransmittanceOverride = surfaceSolarTransmittanceOverride,
    };
}

} // namespace derivean::engine::surfaceSession
