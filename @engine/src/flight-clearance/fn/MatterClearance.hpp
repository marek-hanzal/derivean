#pragma once
#include "spatial-index/schema/MatterSnapshot.hpp"
#include "voxel-collision/schema/CollisionStatus.hpp"

namespace derivean::engine::flightClearance {
// A clear result also excludes any occupied native voxel. Unavailable requires a local native query.
[[nodiscard]] voxelCollision::CollisionStatus matterClearance(const world::MatterSnapshot& matter,
                                                              world::Vector3Double start, world::Vector3Double end,
                                                              double halfWidthMeters);
} // namespace derivean::engine::flightClearance
