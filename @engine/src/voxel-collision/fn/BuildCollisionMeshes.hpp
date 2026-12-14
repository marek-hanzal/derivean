#pragma once
#include "voxel-collision/schema/CollisionMeshes.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::engine::voxelCollision {

[[nodiscard]] std::expected<CollisionMeshes, std::string> buildCollisionMeshes(
    std::span<const voxelGrid::GeometryView> orderedRegions, voxelGrid::VoxelIndex origin,
    std::span<const voxelGrid::VoxelIndex> verifiedSupport);

} // namespace derivean::engine::voxelCollision
