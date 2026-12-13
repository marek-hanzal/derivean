#pragma once

#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-magma/schema/MagmaInventory.hpp"

#include <cstddef>

namespace derivean::simulation::planet {

// Before conduction, isolate the liquid already included in the opening surface stocks.
[[nodiscard]] bool reserveMagmaOutlets(SilicateColumnState& columns, const world::MagmaInventory& magma);

// After transport and radiation, restore the reserved amounts and include new deliveries.
// Only the first oldCount batches have spent this interval at their outlets.
[[nodiscard]] bool releaseMagmaOutlets(SilicateColumnState& columns, world::MagmaInventory& magma, std::size_t oldCount,
                                       double densityKilogramsPerCubicMeter, double seconds);

} // namespace derivean::simulation::planet
