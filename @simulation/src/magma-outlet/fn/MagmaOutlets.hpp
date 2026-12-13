#pragma once

#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-magma/schema/MagmaInventory.hpp"

#include <cstddef>

namespace derivean::simulation::planet {

// Before conduction, isolate the liquid already included in the opening surface stocks.
[[nodiscard]] bool reserveMagmaOutlets(SilicateColumnState& columns, const world::MagmaInventory& magma);

// Restore the reserved prefix after transport and radiation. Any appended batches bypass cooling.
// In the planetary interval new deliveries are posted separately after the fault frames move.
[[nodiscard]] bool releaseMagmaOutlets(SilicateColumnState& columns, world::MagmaInventory& magma, std::size_t oldCount,
                                       double densityKilogramsPerCubicMeter, double seconds);

} // namespace derivean::simulation::planet
