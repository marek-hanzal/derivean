#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include <optional>

namespace derivean::engine::voxelStream {
// Regions use globally anchored 16 by 16 by 16 native voxels (two metres on each edge).
[[nodiscard]] std::optional<RegionCoordinate> regionContaining(world::Vector3Double positionMeters);
[[nodiscard]] std::optional<world::SpaceBox> regionBounds(RegionCoordinate region);
} // namespace derivean::engine::voxelStream
