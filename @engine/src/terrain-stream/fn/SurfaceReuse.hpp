#pragma once
#include "terrain-stream/schema/SurfaceSet.hpp"
#include <limits>

namespace derivean::engine::terrainStream {
[[nodiscard]] SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                                            const voxelStream::Source& source);
[[nodiscard]] bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile,
                              std::size_t preferredHits = std::numeric_limits<std::size_t>::max());
[[nodiscard]] std::shared_ptr<const SurfaceSet> sortedSurface(const SurfaceSet& set);
} // namespace derivean::engine::terrainStream
