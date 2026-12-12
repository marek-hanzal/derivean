#pragma once
#include "world-layout/fn/Pieces.hpp"

namespace derivean::world {

using PatchPlanes = std::array<CutPlane, 6>;
PatchPlanes patchPlanes(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double center);
bool includeInserts(std::vector<SpatialPiece>& pieces, const MaterialInventory& inventory, const MaterialView& view,
                    const MetricCube& cube);
bool includeParts(std::vector<SpatialPiece>& pieces, const MaterialInventory& inventory, const MaterialView& view,
                  const MetricCube& cube);
} // namespace derivean::world
