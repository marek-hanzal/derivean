#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileFrameIdentity.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::terrainTileManager {

struct DesiredTerrainTile {
    TerrainTileKey key{};
    double horizontalDistanceMeters = 0.0;
    double streamPriorityDistanceMeters = 0.0;
    bool isCameraVisible = true;
};

// Partitions visible leaves inside Band A + Band B with +/-20% representation hysteresis, collects near-field shadow
// casters, deterministically compiles priority-ordered missing tiles on core::WorkQueue, and outputs tiles ready for
// atomic GPU upload along with the current hot key set.
void planAndCompileDesiredTerrainTiles(
    std::span<const glm::vec4> culledVisibleChunks, const engine::surfaceExplorer::SurfaceChunkStream& stream,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 horizonRingCenterMeters, double horizonRingInnerHalfExtentMeters,
    bool horizonRingActive, const TerrainTileFrameIdentity& frameIdentity, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t currentFrameNumber, bool& initialWarmupCompletedInOut,
    TerrainTileRepresentationHistoryMap& previousRepresentationByBoundsInOut, TerrainTileCpuCacheMap& tileCacheInOut,
    const TerrainTileGpuArenaState& gpuArenas, std::vector<DesiredTerrainTile>& desiredCameraTilesOut,
    std::vector<DesiredTerrainTile>& desiredShadowOnlyTilesOut,
    std::vector<std::shared_ptr<const CompiledTerrainTile>>& uploadCandidatesOut, TerrainTileKeySet& hotTileKeysOut,
    std::size_t& remainingUnbuiltTileCountOut);

// Resolves a mathematically non-overlapping, zero-hole set of GPU-resident active terrain tiles using strict fallback
// priority (exact -> alternate representation -> 4 finer children -> coarser parent), computes dynamic fluid 2:1
// coarse-edge stitch masks against the actually emitted fluid tiles, and builds all solid/fluid draw batches.
void resolveActiveTerrainDrawBatches(std::span<const DesiredTerrainTile> desiredCameraTiles,
                                     std::span<const DesiredTerrainTile> desiredShadowOnlyTiles,
                                     const world::PlanetSurfaceUniforms& surfaceUniforms,
                                     std::uint64_t currentFrameNumber, TerrainTileGpuArenaState& gpuArenasInOut,
                                     TerrainTileDrawBatches& drawBatchesOut);

} // namespace derivean::render::terrainTileManager
