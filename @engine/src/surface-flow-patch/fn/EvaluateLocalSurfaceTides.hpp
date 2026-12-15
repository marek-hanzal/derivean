#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

struct SurfaceMixtureProperties {
    double densityKilogramsPerCubicMeter = 3300.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.5e5;
    double solidusTemperatureKelvin = 1400.0;
    double liquidusTemperatureKelvin = 2000.0;
    double liquidViscosityPascalSeconds = 1.0;
    double solidReferenceViscosityPascalSeconds = 1.0e21;
    double meltPercolationThreshold = 0.40;
    double thermalConductivityWattsPerMeterKelvin = 4.0;
    double surfaceEmissivity = 0.92;
    double surfaceAlbedo = 0.12;
};

struct LocalAstronomicalTidalForcing {
    double equilibriumTidalBulgeMeters = 0.0;
    double swellAmplitudeMeters = 0.0;
    double lunarTidalPotentialScale = 0.0;
    double solarTidalPotentialScale = 0.0;
    glm::dvec3 moonDirectionUnit{1.0, 0.0, 0.0};
    glm::dvec3 sunDirectionUnit{0.0, 0.0, 1.0};
    double solarIrradianceWattsPerSquareMeter = 0.0;
};

struct WorldSpaceSwellSample {
    double elevationMeters = 0.0;
    glm::dvec3 dischargeVectorSquareMetersPerSecond{0.0, 0.0, 0.0};
};

// Evaluates zero-pressure mixture EOS properties strictly from MaterialEquationOfState (zero material branches).
[[nodiscard]] SurfaceMixtureProperties evaluateSurfaceMixtureAtZeroPressure(
    const simulation::thermodynamics::ThermodynamicState& state) noexcept;

// Evaluates live lunar + solar degree-2 tidal forcing and solar irradiance on the local patch.
[[nodiscard]] LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock) noexcept;

// Evaluates progressive multi-directional gravity-wave swells strictly in fixed planet-body world coordinates
// (zero dependence on patch center or player position), depth-limited so troughs never carve dry craters.
[[nodiscard]] WorldSpaceSwellSample evaluateWorldSpaceSwellWave(glm::dvec3 unitDirection, double planetRadiusMeters,
                                                                double gravityMetersPerSecondSquared,
                                                                double equilibriumDepthMeters,
                                                                double swellAmplitudeMeters,
                                                                double elapsedClockSeconds) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
