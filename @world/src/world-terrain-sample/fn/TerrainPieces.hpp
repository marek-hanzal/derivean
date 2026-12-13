#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-terrain-sample/schema/TerrainPiece.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-voxel/schema/MetricCube.hpp"

#include <vector>

namespace derivean::world {

// Clip the full angular column inside a near-surface metric cube. Both
// the upper silicate and the adjacent void participate in the partition.
[[nodiscard]] bool appendTerrainPieces(const Terrain& terrain, const WorldGrid& grid, const MetricCube& cube,
                                       std::uint32_t cellIndex, std::vector<TerrainPiece>& pieces);

} // namespace derivean::world
