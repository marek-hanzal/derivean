#pragma once
#include "world-layout/fn/PatchGeometry.hpp"
#include "world-layout/schema/MaterialRegion.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

// Assembly validates geometry and coverage of every existing owner before publication.
[[nodiscard]] bool assignLayout(MaterialInventory& inventory, VolumeAddress root, MaterialLayout layout);
[[nodiscard]] MaterialRegion regionOf(const MaterialView& view, const MaterialFill* fill,
                                      std::optional<PartIdentity> body = {});
[[nodiscard]] MaterialRegion materialAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters);
} // namespace derivean::world
