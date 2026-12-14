#pragma once
#include "voxel-collision/schema/CollisionFace.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <vector>

namespace derivean::engine::voxelCollision {

struct CollisionMeshes {
    JPH::ShapeRefC matter;
    JPH::ShapeRefC support;
    std::vector<CollisionFace> faces;
};

} // namespace derivean::engine::voxelCollision
