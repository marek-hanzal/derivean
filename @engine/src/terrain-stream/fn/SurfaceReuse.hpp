#pragma once
#include "terrain-stream/schema/SurfaceSet.hpp"
#include <span>

namespace derivean::engine::terrainStream {
[[nodiscard]] SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                                            const voxelStream::Source& source);
// Only tile wrappers and geometry storage, using the same units as SurfaceSet::storageBytes.
[[nodiscard]] std::size_t uniqueSurfaceBytes(std::span<const SurfaceSet* const> sets);
// Append one distinct tile in near-first request order. The first denial ends the sweep.
[[nodiscard]] bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile);
[[nodiscard]] std::shared_ptr<const SurfaceSet> sortedSurface(const SurfaceSet& set);
} // namespace derivean::engine::terrainStream
