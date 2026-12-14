#pragma once
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-collision/schema/CollisionFace.hpp"

#include <optional>

namespace derivean::engine::voxelCollision {

[[nodiscard]] std::optional<CollisionContact> readRayContact(const CollisionFace& face,
                                                             world::Vector3Double startMeters,
                                                             world::Vector3Double directionMeters, double lengthMeters);

} // namespace derivean::engine::voxelCollision
