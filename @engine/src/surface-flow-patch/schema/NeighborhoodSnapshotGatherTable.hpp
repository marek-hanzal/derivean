#pragma once

#include "surface-flow-patch/schema/NeighborhoodSnapshotGatherCell.hpp"
#include "surface-flow-patch/schema/PrecomputedOwnerOverlayCell.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Cached static neighborhood gather table plus reusable per-owner precomputed overlay scratch owned by a tile.
struct NeighborhoodSnapshotGatherTable {
    WorldSurfaceFlowTileKey activeTileKey{};
    std::uint32_t snapshotSideCells = 0U;
    std::uint32_t tileGridSideCells = 0U;
    double cellSpacingMeters = 0.0;
    double planetRadiusMeters = 0.0;
    std::vector<WorldSurfaceFlowTileKey> ownerTileKeys;
    std::vector<NeighborhoodSnapshotGatherCell> cells;
    std::vector<PrecomputedOwnerOverlayCell> ownerOverlayScratch;
    std::vector<std::size_t> ownerOverlayOffsetsScratch;
};

} // namespace derivean::engine::surfaceFlowPatch
