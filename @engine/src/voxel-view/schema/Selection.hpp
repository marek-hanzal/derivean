#pragma once
#include "voxel-collision/schema/CollisionReading.hpp"
#include "voxel-view/schema/Ray.hpp"

namespace derivean::engine::voxelView {
struct Selection {
    Ray ray;
    voxelCollision::CollisionReading matter;
};
} // namespace derivean::engine::voxelView
