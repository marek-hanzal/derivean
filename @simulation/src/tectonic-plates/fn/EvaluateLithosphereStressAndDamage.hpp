#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::tectonicPlates {

[[nodiscard]] bool evaluateLithosphereStressAndDamage(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared, bool enableTectonicPlates,
    double stepDeltaSeconds, TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
