#pragma once
#include "voxel-collision/schema/CollisionStatus.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::terrainStream {
struct TerrainFrame;
}

namespace derivean::engine::voxelStream {
struct Frame;
}

namespace derivean::engine::flightClearance {
inline constexpr double eyeRadiusMeters = voxelGrid::VoxelEdgeMeters / 4;
// Discovery allowance for local float coordinates and the Jolt mesh codec (voxel-collision.md).
inline constexpr double nativeEyeRadiusMeters = eyeRadiusMeters + 1. / 1024;
inline constexpr double maximumStopTravelMeters = voxelGrid::VoxelEdgeMeters / 8;
inline constexpr double maximumStopChordErrorMeters = 1. / 1024;
// Keep room for the first interval that moveFlight can reject without further subdivision.
inline constexpr double windowReserveMeters = maximumStopTravelMeters + maximumStopChordErrorMeters;

[[nodiscard]] const voxelStream::Frame* matchingFrame(const planetRun::Snapshot& snapshot,
                                                      const terrainStream::TerrainFrame* terrain);

[[nodiscard]] voxelCollision::CollisionStatus checkClearance(const planetRun::Snapshot& snapshot,
                                                             const voxelStream::Frame* native,
                                                             world::Vector3Double start, world::Vector3Double end,
                                                             double chordErrorMeters, bool requireNative);
} // namespace derivean::engine::flightClearance
