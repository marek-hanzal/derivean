#pragma once
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::world::archive {
void validateBlock(const MaterialInventory& inventory, const MaterialBlock& block);
void validateMetadata(const MaterialInventory& inventory);
} // namespace derivean::world::archive
