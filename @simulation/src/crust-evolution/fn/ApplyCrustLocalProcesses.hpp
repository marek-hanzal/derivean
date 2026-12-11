#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "crust-evolution/schema/CrustTransportDeltas.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

// Apply per-cell hotspot plume basaltic volcanism, pressure-gated arclogite & deep root delamination,
// coupled crustal enthalpy & radiogenic HPE updates, mass-weighted age advancement, and derived cell updates.
[[nodiscard]] bool applyCrustLocalProcessesAndFinalize(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, const CrustTransportDeltas& transportDeltas,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, MantleCrustThermalCoupling* thermalCoupling, CrustSubcycleRates& subcycleRates,
    CrustStepRateAccumulators& stepAccumulators);

} // namespace derivean::simulation::crustEvolution
