#pragma once
#include "world-material/fn/Inventory.hpp"

namespace derivean::world::storage {
// The caller owns identifier allocation. Repacking an existing range
// preserves identifiers, whereas assembly requires unnumbered input.
bool storeRange(MaterialInventory& inventory, const VolumeAddress& address,
                std::span<const MaterialContribution> contributions, bool mixed);
} // namespace derivean::world::storage
