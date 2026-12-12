#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::simulation::magma {

// Rebuild the local thermodynamic state and its reductions from the reservoirs.
[[nodiscard]] bool refreshMagmaOcean(MagmaOcean& ocean, const world::MaterialInventory& inventory);

} // namespace derivean::simulation::magma
