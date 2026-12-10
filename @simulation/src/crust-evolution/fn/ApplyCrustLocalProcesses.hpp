#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "crust-evolution/schema/CrustTransportDeltas.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

// Apply per-cell hotspot plume basaltic volcanism, pressure-gated eclogite/arclogite root delamination,
// mass-weighted crustal & area-weighted thermal plate age advancement, and derived cell updates for one subcycle.
[[nodiscard]] bool applyCrustLocalProcessesAndFinalize(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, const CrustTransportDeltas& transportDeltas,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators);

} // namespace derivean::simulation::crustEvolution
