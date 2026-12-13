#pragma once

#include "thermal-contact/schema/ThermalContact.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::planet {

// Each internal silicate face once, first < second. Both endpoints index
// (radialIndex - grid.transitionIntervals) * grid.totalCellCount + surfaceCell.
// The first sphere borders metal and the single interval above the surface is empty.
[[nodiscard]] std::optional<std::vector<ThermalContact>> thermalContacts(const world::WorldGrid& grid);

} // namespace derivean::simulation::planet
