#pragma once

#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain-material/schema/TerrainFragment.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include "world-voxel/schema/VoxelIntersection.hpp"

#include <vector>

namespace derivean::world {

// An empty list leaves the ordinary radial and layout cuts in charge.
// A failed reconstruction must never fall back to the mean surface.
[[nodiscard]] bool measureTerrain(const MaterialInventory& inventory, const MetricCube& cube,
                                  const VoxelIntersection& reference, std::vector<TerrainFragment>& fragments);

} // namespace derivean::world
