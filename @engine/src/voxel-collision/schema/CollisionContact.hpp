#pragma once
#include "voxel-grid/schema/VoxelFace.hpp"
#include "voxel-grid/schema/VoxelIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::voxelCollision {

struct CollisionContact {
    voxelGrid::VoxelIndex voxel;
    voxelGrid::VoxelFace face;
    world::Vector3Double positionMeters;
    double distanceMeters;
    bool hasVerifiedSupport;
};

} // namespace derivean::engine::voxelCollision
