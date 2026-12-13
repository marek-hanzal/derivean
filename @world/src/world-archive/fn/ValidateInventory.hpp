#pragma once
#include "world-archive/schema/RecordedOwners.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::world::archive {
[[nodiscard]] RecordedOwners recordOwners(const MaterialInventory& inventory);
void validateBlock(const MaterialInventory& inventory, const MaterialBlock& block, RecordedOwners& owners);
void validateMetadata(const MaterialInventory& inventory, RecordedOwners& owners);
} // namespace derivean::world::archive
