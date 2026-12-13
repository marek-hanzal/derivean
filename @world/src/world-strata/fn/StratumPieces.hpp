#pragma once

#include "world-layout/fn/Pieces.hpp"

namespace derivean::world {

[[nodiscard]] bool includeStrata(std::vector<SpatialPiece>& pieces, const MaterialView& view, const MetricCube& cube);
void clipRadialLimits(ContactWindow& window, const MaterialInventory& inventory, const MetricCube& cube,
                      const SpatialPiece& piece);

} // namespace derivean::world
