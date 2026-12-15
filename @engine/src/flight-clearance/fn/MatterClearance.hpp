#pragma once
#include "spatial-index/schema/MatterSnapshot.hpp"
#include "voxel-collision/schema/CollisionStatus.hpp"

namespace derivean::engine::flightClearance {
// A clear result also excludes any occupied native voxel. Unavailable requires a local native query.
// Only the worker widens the outer search for the next step. It cannot change a physical hit.
[[nodiscard]] voxelCollision::CollisionStatus matterClearance(const world::MatterSnapshot& matter,
                                                              world::Vector3Double start, world::Vector3Double end,
                                                              double halfWidthMeters, double nativeReserveMeters = 0);
} // namespace derivean::engine::flightClearance
