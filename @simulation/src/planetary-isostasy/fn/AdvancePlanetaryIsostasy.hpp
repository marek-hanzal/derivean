#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::planetaryIsostasy {

[[nodiscard]] PlanetaryIsostasyPlanetState initializePlanetaryIsostasyState(const sphere::VoronoiSphereGrid& grid);

// Advances planetary Airy+Pratt+dynamic+trench isostasy, viscoelastic rebound, area-weighted zero-mean datum
// centering, and hypsometry atomically into `state`. Returns false without mutating `state` on invalid/non-finite
// inputs.
[[nodiscard]] bool advancePlanetaryIsostasyPlanetState(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const crustEvolution::CrustPlanetState& crustState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, bool enableMantleConvection, bool enablePlanetaryIsostasy,
    double stepDeltaSeconds, PlanetaryIsostasyPlanetState& state);

} // namespace derivean::simulation::planetaryIsostasy
