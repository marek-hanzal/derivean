#pragma once
#include "planet/schema/LocalTerrainFrame.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] nlohmann::json describeVoxel(const LocalTerrainFrame* local, engine::voxelGrid::VoxelIndex index);
} // namespace derivean::application
