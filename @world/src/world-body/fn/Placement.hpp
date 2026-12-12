#pragma once
#include "world-body/fn/Motion.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

// Assemble a candidate snapshot in declared free space. Placement does not integrate a trajectory.
[[nodiscard]] bool assignPart(MaterialInventory& inventory, PartIdentity identity, MovingPart part);

// Private transfer candidate only. All portions have been withdrawn from their former owners.
namespace transfer {
[[nodiscard]] bool attachPart(MaterialInventory& inventory, PartIdentity identity, MovingPart part);
}

[[nodiscard]] bool placePart(MaterialInventory& inventory, PartIdentity identity, Vector3Double originMeters,
                             Quaternion orientation);

} // namespace derivean::world
