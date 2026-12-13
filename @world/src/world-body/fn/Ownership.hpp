#pragma once
#include "world-frame/fn/Transform.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

// A mixture shares its support. An unlocated, separate portion has none.
[[nodiscard]] double portionSupportCubicMeters(const MaterialInventory& inventory, const PortionAddress& address);
[[nodiscard]] MaterialPortion portionAt(const MaterialInventory& inventory, const PortionAddress& address);
[[nodiscard]] const MaterialIdentity& identityAt(const MaterialInventory& inventory, const PortionAddress& address);
[[nodiscard]] MaterialFrame ownerFrame(const MaterialInventory& inventory, const MaterialOwner& owner);

} // namespace derivean::world
