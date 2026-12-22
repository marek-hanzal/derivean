#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "surface-flow-patch/schema/LocalAstronomicalTidalForcing.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "time/schema/SimulationClock.hpp"

#include <glm/vec3.hpp>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Evaluates pure live lunar + solar degree-2 gravitational tidal potential amplitude and local solar irradiance
// directly from @simulation/src/astronomy (zero artificial sinusoidal wave or swell generator).
[[nodiscard]] LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride = nullptr) noexcept;

// Evaluates the absolute degree-2 gravitational tidal potential [J/kg] at a unit sphere direction.
[[nodiscard]] double evaluateAbsoluteTidalPotentialJoulesPerKilogram(const LocalAstronomicalTidalForcing& forcing,
                                                                     glm::dvec3 directionUnit) noexcept;

// Evaluates the degree-2 gravitational tidal potential [J/kg] relative to patch center for full binary64 precision.
[[nodiscard]] double evaluateRelativeTidalPotentialJoulesPerKilogram(
    const LocalAstronomicalTidalForcing& forcing, glm::dvec3 cellDirectionUnit,
    double centerTidalPotentialJoulesPerKilogram) noexcept;

// Updates per-cell astronomical Moon + Sun degree-2 tidal potential, local solar irradiance, and resting
// equilibrium open-boundary head across the entire patch (zero artificial wave pump).
void applyPatchAstronomicalForcing(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& clock, core::WorkQueue* workQueue = nullptr,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
