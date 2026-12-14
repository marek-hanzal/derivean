#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-stream/schema/RegionCoordinate.hpp"
#include <expected>
#include <optional>
#include <string>
#include <vector>

namespace derivean::engine::voxelStream {
[[nodiscard]] std::optional<RegionCoordinate> regionContaining(world::Vector3Double positionMeters);
[[nodiscard]] std::optional<voxelGrid::VoxelBox> regionBox(RegionCoordinate region);
[[nodiscard]] std::expected<std::vector<RegionCoordinate>, std::string> regionsCovering(
    world::SpaceBox bounds, world::Vector3Double focusMeters);
} // namespace derivean::engine::voxelStream
