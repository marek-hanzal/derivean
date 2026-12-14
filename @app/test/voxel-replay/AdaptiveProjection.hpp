#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "voxel-collision/schema/CollisionContact.hpp"
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-stream/schema/Source.hpp"

namespace derivean::engine::test::voxelReplay {
void checkVoxelSeam(const voxelGrid::Geometry& streamed, const voxelCollision::CollisionContact& hit);
void checkStationarySubdivision(const planetRun::Snapshot& original, world::Vector3Double surfaceMeters);
void checkLateCollision(const voxelStream::Source& previous, const voxelStream::Source& next,
                        world::Vector3Double surfaceMeters);
} // namespace derivean::engine::test::voxelReplay
