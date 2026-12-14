#pragma once
#include "terrain-stream/schema/SurfaceSet.hpp"
#include <span>

namespace derivean::engine::terrainStream {
[[nodiscard]] SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                                            const voxelStream::Source& source);
[[nodiscard]] bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile);
[[nodiscard]] std::shared_ptr<const SurfaceSet> sortedSurface(SurfaceSet set);
} // namespace derivean::engine::terrainStream
