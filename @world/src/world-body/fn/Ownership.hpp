#pragma once
#include "world-frame/fn/Transform.hpp"
#include "world-material/fn/Inventory.hpp"

namespace derivean::world {

[[nodiscard]] const MaterialPortion& portionAt(const MaterialInventory& inventory, const PortionAddress& address);
[[nodiscard]] const MaterialIdentity& identityAt(const MaterialInventory& inventory, const PortionAddress& address);
[[nodiscard]] MaterialFrame ownerFrame(const MaterialInventory& inventory, const MaterialOwner& owner);

} // namespace derivean::world
