#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-tile-manager/fn/PlanCdlodTerrainQuadtree.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileFrameIdentity.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::terrainTileManager {

// Plans the balanced 2:1 64x64 CDLOD quadtree from 0 m to 524+ km with 25% hysteresis, compiles missing or stale
// tiles in parallel on core::WorkQueue while retaining rev N GPU slots until rev N+1 swaps in atomically, and outputs
// priority-ordered GPU upload candidates along with the current hot spatial bounds set.
void planAndCompileDesiredTerrainTiles(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const TerrainTileFrameIdentity& frameIdentity, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
    std::uint64_t currentFrameNumber, bool& initialWarmupCompletedInOut,
    CdlodQuadtreeHysteresisState& hysteresisStateInOut, TerrainTileCpuCacheMap& tileCacheInOut,
    const TerrainTileGpuArenaState& gpuArenas, std::vector<DesiredTerrainTile>& desiredCameraTilesOut,
    std::vector<DesiredTerrainTile>& desiredShadowOnlyTilesOut,
    std::vector<std::shared_ptr<const CompiledTerrainTile>>& uploadCandidatesOut, TerrainTileBoundsSet& hotBoundsOut,
    std::size_t& remainingUnbuiltTileCountOut, double& tileBakeMillisecondsOut);

// Resolves a mathematically non-overlapping, zero-hole set of GPU-resident active terrain tiles using strict spatial
// fallback priority (exact -> 4 finer children -> coarser parent), computes dynamic 4-bit coarseEdgesMask stitching
// against the actually emitted tiles for both CDLOD solid and fluid passes, and populates all draw batches & telemetry.
void resolveActiveTerrainDrawBatches(std::span<const DesiredTerrainTile> desiredCameraTiles,
                                     std::span<const DesiredTerrainTile> desiredShadowOnlyTiles,
                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                     const world::PlanetSurfaceUniforms& surfaceUniforms,
                                     std::uint64_t currentFrameNumber, TerrainTileGpuArenaState& gpuArenasInOut,
                                     TerrainTileDrawBatches& drawBatchesOut);

} // namespace derivean::render::terrainTileManager
