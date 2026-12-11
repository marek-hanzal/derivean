#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

[[nodiscard]] CrustPlanetState initializeCrustPlanetState(const sphere::VoronoiSphereGrid& grid,
                                                          double initialTotalSilicateMassKilograms);

// Atomically advance conserved crustal reservoirs, oceanic age, subduction arc growth, collision orogeny,
// local conductive Stefan quench solidification, molten-crust thermal remelting, hotspot volcanism, arclogite/root
// delamination, coupled mantle-crust enthalpy & radiogenic HPE exchange, and the closed silicate mass & radiogenic
// ledger over stepDeltaSeconds.
[[nodiscard]] bool advanceCrustEvolutionPlanetState(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, bool enableCrustEvolution, double stepDeltaSeconds,
    double elapsedEndSeconds, CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling = nullptr,
    CrustSubcycleWorkspace* subcycleWorkspace = nullptr);

} // namespace derivean::simulation::crustEvolution
