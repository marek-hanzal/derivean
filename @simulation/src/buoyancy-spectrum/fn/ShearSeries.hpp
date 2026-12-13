#pragma once

#include "world-grid/schema/WorldGrid.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::planet {

// Meters per unit density weighting, indexed by Chebyshev order and deep layer.
// Sum against T_j(I - 2 L / bound) on the mean-free field, with no extra half at j = 0.
// The constant mode requires its own loadProjection at zero wave number.
[[nodiscard]] std::vector<std::array<double, 3>> shearSeries(const world::WorldGrid& grid, double bound);

} // namespace derivean::simulation::planet
