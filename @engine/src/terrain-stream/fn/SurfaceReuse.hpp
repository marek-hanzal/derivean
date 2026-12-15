#pragma once
#include "terrain-stream/schema/SurfaceSet.hpp"
#include <limits>
#include <span>

namespace derivean::engine::terrainStream {
[[nodiscard]] SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                                            const voxelStream::Source& source);
// Only tile wrappers and geometry storage, using the same units as SurfaceSet::storageBytes.
[[nodiscard]] std::size_t uniqueSurfaceBytes(std::span<const SurfaceSet* const> sets);
[[nodiscard]] bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile,
                              std::size_t preferredHits = std::numeric_limits<std::size_t>::max());
[[nodiscard]] std::shared_ptr<const SurfaceSet> sortedSurface(const SurfaceSet& set);
} // namespace derivean::engine::terrainStream
