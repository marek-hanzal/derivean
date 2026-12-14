#pragma once
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-collision/schema/CollisionStatus.hpp"

#include <optional>

namespace derivean::engine::voxelCollision {

struct CollisionReading {
    CollisionStatus status = CollisionStatus::unavailable;
    std::optional<CollisionContact> contact;
};

} // namespace derivean::engine::voxelCollision
