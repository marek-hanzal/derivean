#pragma once
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

// Assembly validates geometry and coverage of every existing owner before publication.
[[nodiscard]] bool assignLayout(MaterialInventory& inventory, VolumeAddress root, MaterialLayout layout);
[[nodiscard]] MaterialRegion regionOf(const MaterialView& view, const MaterialFill* fill);
[[nodiscard]] MaterialRegion materialAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters);
[[nodiscard]] std::array<double, 3> framePosition(const MaterialLayout& layout, Vector3Double positionMeters);
} // namespace derivean::world
