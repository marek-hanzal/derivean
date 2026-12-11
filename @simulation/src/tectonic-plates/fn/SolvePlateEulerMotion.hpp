#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/PlateEdgeCrustForcing.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] bool solvePlateEulerMotionAndBoundaries(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    double surfaceGravityMetersPerSecondSquared, TectonicPlatePlanetState& plateState,
    std::span<const PlateEdgeCrustForcing> edgeCrustForcings = {},
    std::span<const double> cellGravitationalPotentialsNewtonsPerMeter = {});

} // namespace derivean::simulation::tectonicPlates
