#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "crust-evolution/schema/CrustSubcycleWorkspace.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

// Advance one CFL-bounded conservative finite-volume crustal transport & differentiation subcycle on the SCVT mesh.
// Returns false on non-finite values; guarantees exact silicate mass, enthalpy, and HPE conservation.
[[nodiscard]] bool applyCrustEvolutionSubcycle(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double subcycleDeltaSeconds, double elapsedEndSeconds,
    double& availableMantleMassKilograms, CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling,
    CrustSubcycleWorkspace& workspace, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators);

} // namespace derivean::simulation::crustEvolution
