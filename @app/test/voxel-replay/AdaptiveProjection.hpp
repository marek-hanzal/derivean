#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "voxel-grid/schema/Geometry.hpp"
#include "voxel-stream/schema/Source.hpp"

namespace derivean::engine::test::voxelReplay {
void checkVoxelSeam(const voxelGrid::Geometry& streamed, voxelGrid::VoxelIndex picked);
void checkRefinedMaterial(const planetRun::Snapshot& original, const planetRun::Snapshot& refined);
void checkStableSurface(const voxelStream::Source& original, const voxelStream::Source& refined,
                        world::Vector3Double surfaceMeters);
void checkLateCollision(const voxelStream::Source& previous, const voxelStream::Source& next,
                        world::Vector3Double surfaceMeters);
} // namespace derivean::engine::test::voxelReplay
