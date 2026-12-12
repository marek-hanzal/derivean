#pragma once
#include "world-layout/fn/Pieces.hpp"

namespace derivean::world {
bool appendConnected(std::vector<SpatialPiece>& output, const MaterialInventory& inventory, const MetricCube& cube,
                     const SpatialPiece& piece);
} // namespace derivean::world
