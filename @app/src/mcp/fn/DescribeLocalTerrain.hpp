#pragma once
#include "planet/schema/LocalTerrainFrame.hpp"
#include "voxel-grid/schema/VoxelFace.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application {
[[nodiscard]] nlohmann::json describeLocalTerrain(const LocalTerrainFrame& local);
void describeLocalTerrainRay(nlohmann::json& data, const LocalTerrainFrame* local, const nlohmann::json& arguments);
[[nodiscard]] nlohmann::json describeVoxelContact(const engine::voxelCollision::CollisionContact& contact);
[[nodiscard]] nlohmann::json describeVoxelIndex(engine::voxelGrid::VoxelIndex index);
[[nodiscard]] const char* voxelFaceName(engine::voxelGrid::VoxelFace face);
} // namespace derivean::application
