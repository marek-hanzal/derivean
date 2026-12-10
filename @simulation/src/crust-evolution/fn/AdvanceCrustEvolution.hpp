#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] CrustPlanetState initializeCrustPlanetState(const sphere::VoronoiSphereGrid& grid,
                                                          double initialTotalSilicateMassKilograms);

// Atomically advance conserved crustal reservoirs, oceanic age, subduction arc growth, collision orogeny,
// hotspot volcanism, eclogite delamination, and the exact silicate mass ledger over stepDeltaSeconds.
[[nodiscard]] bool advanceCrustEvolutionPlanetState(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, bool isMagmaOceanLockedUp, bool enableCrustEvolution,
    double stepDeltaSeconds, double elapsedEndSeconds, CrustPlanetState& crustState);

} // namespace derivean::simulation::crustEvolution
