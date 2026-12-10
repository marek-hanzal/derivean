#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/CrustStepRateAccumulators.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "math/type/Vector3Double.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::crustEvolution {

// Advance one CFL-bounded conservative finite-volume crustal transport & differentiation subcycle on the SCVT mesh.
// Returns false on non-finite values; guarantees exact silicate mass conservation and strictly non-negative columns.
[[nodiscard]] bool applyCrustEvolutionSubcycle(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState,
    std::span<const math::Vector3Double> cellAngularVelocities, std::span<const double> edgeRidgeThicknessMeters,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double subcycleDeltaSeconds, double elapsedEndSeconds, double& availableMantleMassKilograms,
    CrustPlanetState& crustState, CrustSubcycleRates& subcycleRates, CrustStepRateAccumulators& stepAccumulators);

} // namespace derivean::simulation::crustEvolution
