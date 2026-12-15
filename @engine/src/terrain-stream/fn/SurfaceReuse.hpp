#pragma once
#include "terrain-stream/schema/SurfaceSet.hpp"

namespace derivean::engine::terrainStream {
[[nodiscard]] SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                                            const voxelStream::Source& source);
// Append one distinct tile in near-first request order. The first denial ends the sweep.
[[nodiscard]] bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile);
[[nodiscard]] std::shared_ptr<const SurfaceSet> sortedSurface(const SurfaceSet& set);
} // namespace derivean::engine::terrainStream
