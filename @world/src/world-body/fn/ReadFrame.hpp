#pragma once
#include "world-body/schema/FrameReading.hpp"
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::world {

// Re-query the same support from local coordinates. No new portion is allocated.
[[nodiscard]] FrameReading readFrame(const MaterialInventory& inventory, const MaterialRegion& region,
                                     const MetricCube& probe);

} // namespace derivean::world
