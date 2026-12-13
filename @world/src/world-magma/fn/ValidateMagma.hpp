#pragma once

namespace derivean::world {

struct MagmaInventory;
struct MaterialInventory;
struct WorldGrid;

// Opening accounts can be checked before their material planes have been restored.
[[nodiscard]] bool validMagma(const WorldGrid& grid, const MagmaInventory& magma) noexcept;

// Also check the sum of all active batches against each actual upper stock.
[[nodiscard]] bool validMagma(const MaterialInventory& inventory) noexcept;

} // namespace derivean::world
