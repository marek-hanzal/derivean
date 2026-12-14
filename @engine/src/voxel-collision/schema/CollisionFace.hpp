#pragma once
#include "voxel-grid/schema/VoxelFace.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"

namespace derivean::engine::voxelCollision {

struct CollisionFace {
    voxelGrid::VoxelIndex voxel;
    voxelGrid::VoxelFace face;
    bool hasVerifiedSupport;
};

} // namespace derivean::engine::voxelCollision
