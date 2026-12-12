#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-volume/schema/VolumePartition.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include "world-voxel/schema/VoxelIntersection.hpp"

#include <optional>

namespace derivean::world {

// A local cube has a diagonal shorter than the central half-width. This ensures a positive
// panel scale over the entire cube whenever that panel intersects it.
// Only positive volumes are reported. A failed numerical closure is distinct from an exterior cube.
[[nodiscard]] std::optional<VoxelIntersection> intersectCube(const WorldGrid& grid, const VolumePartition& partition,
                                                             const MetricCube& cube);

} // namespace derivean::world
