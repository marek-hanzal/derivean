#pragma once

#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>

namespace derivean::simulation::tectonicPlates {

void segmentTectonicPlates(const sphere::VoronoiSphereGrid& grid,
                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                           bool enableTectonicPlates, TectonicPlatePlanetState& plateState);

} // namespace derivean::simulation::tectonicPlates
