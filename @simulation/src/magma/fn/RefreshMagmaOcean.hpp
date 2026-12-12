#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "world-grid/schema/WorldGrid.hpp"

namespace derivean::simulation::magma {

// Rebuild the local thermodynamic state and its reductions from the reservoirs.
[[nodiscard]] bool refreshMagmaOcean(MagmaOcean& ocean, const world::WorldGrid& grid);

} // namespace derivean::simulation::magma
