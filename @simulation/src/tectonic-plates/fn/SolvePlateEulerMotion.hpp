#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] bool solvePlateEulerMotionAndBoundaries(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    double surfaceGravityMetersPerSecondSquared, TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
