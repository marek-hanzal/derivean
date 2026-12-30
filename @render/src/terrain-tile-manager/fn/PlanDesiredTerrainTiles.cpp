#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"

#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/CompileTerrainTile.hpp"
#include "terrain-tile-manager/fn/PlanCdlodTerrainQuadtree.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager {

void planAndCompileDesiredTerrainTiles(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const TerrainTileFrameIdentity& frameIdentity, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
    std::uint64_t currentFrameNumber, bool& initialWarmupCompletedInOut,
    CdlodQuadtreeHysteresisState& hysteresisStateInOut, TerrainTileCpuCacheMap& tileCacheInOut,
    const TerrainTileGpuArenaState& gpuArenas, std::vector<DesiredTerrainTile>& desiredCameraTilesOut,
    std::vector<DesiredTerrainTile>& desiredShadowOnlyTilesOut,
    std::vector<std::shared_ptr<const CompiledTerrainTile>>& uploadCandidatesOut, TerrainTileBoundsSet& hotBoundsOut,
    std::size_t& remainingUnbuiltTileCountOut, double& tileBakeMillisecondsOut) {
    uploadCandidatesOut.clear();
    hotBoundsOut.clear();
    remainingUnbuiltTileCountOut = 0U;
    tileBakeMillisecondsOut = 0.0;

    planCdlodTerrainQuadtree(explorer, relief, planetRadiusMeters, surfaceUniforms, tileCacheInOut,
                             hysteresisStateInOut, desiredCameraTilesOut, desiredShadowOnlyTilesOut);

    std::vector<DesiredTerrainTile>& prioritizedDesired = hysteresisStateInOut.prioritizedDesiredScratch;
    prioritizedDesired.clear();
    prioritizedDesired.reserve(desiredCameraTilesOut.size() + desiredShadowOnlyTilesOut.size());
    prioritizedDesired.insert(prioritizedDesired.end(), desiredCameraTilesOut.begin(), desiredCameraTilesOut.end());
    prioritizedDesired.insert(prioritizedDesired.end(), desiredShadowOnlyTilesOut.begin(),
                              desiredShadowOnlyTilesOut.end());
    std::sort(prioritizedDesired.begin(), prioritizedDesired.end(),
              [](const DesiredTerrainTile& left, const DesiredTerrainTile& right) noexcept {
                  if (left.streamPriorityDistanceMeters != right.streamPriorityDistanceMeters) {
                      return left.streamPriorityDistanceMeters < right.streamPriorityDistanceMeters;
                  }
                  return left.boundsKey < right.boundsKey;
              });

    const TerrainTileContentRevision targetRevision{
        .sourceMatterRevision = frameIdentity.sourceMatterRevision,
        .liveOverlayRevision = frameIdentity.liveOverlayRevision,
    };

    std::vector<DesiredTerrainTile>& missingOrStaleDesired = hysteresisStateInOut.missingOrStaleDesiredScratch;
    missingOrStaleDesired.clear();
    missingOrStaleDesired.reserve(prioritizedDesired.size());
    if (hotBoundsOut.bucket_count() < prioritizedDesired.size() * 2U + 16U) {
        hotBoundsOut.reserve(prioritizedDesired.size() * 2U + 16U);
    }
    for (const DesiredTerrainTile& desired : prioritizedDesired) {
        hotBoundsOut.insert(desired.boundsKey);
        const auto gpuIterator = gpuArenas.residentTiles.find(desired.boundsKey);
        const bool residentOnGpu = gpuIterator != gpuArenas.residentTiles.end() &&
                                   gpuIterator->second.atomicallyResident &&
                                   gpuIterator->second.contentRevision == targetRevision;
        const auto cacheIterator = tileCacheInOut.find(desired.boundsKey);
        const bool validInCpuCache = cacheIterator != tileCacheInOut.end() && cacheIterator->second.tile &&
                                     cacheIterator->second.tile->contentRevision == targetRevision &&
                                     (residentOnGpu || !cacheIterator->second.tile->cpuGeometryReleasedAfterUpload);
        if (residentOnGpu || validInCpuCache) {
            if (cacheIterator != tileCacheInOut.end()) {
                cacheIterator->second.lastUsedFrame = currentFrameNumber;
            }
        } else {
            missingOrStaleDesired.push_back(desired);
        }
    }

    if (!missingOrStaleDesired.empty()) {
        const auto bakeStarted = std::chrono::steady_clock::now();
        const std::size_t frameBuildBudget =
            allowProgressiveStreaming
                ? static_cast<std::size_t>(initialWarmupCompletedInOut ? terrainTileSteadyBuildBudgetPerFrame
                                                                       : terrainTileWarmupBuildBudgetPerFrame)
                : missingOrStaleDesired.size();
        const std::size_t buildCount = std::min(missingOrStaleDesired.size(), frameBuildBudget);
        remainingUnbuiltTileCountOut = missingOrStaleDesired.size() - buildCount;

        std::vector<CompiledTerrainTile> builtTiles(buildCount);
        const auto compileSingleTile = [&](std::size_t index) {
            const DesiredTerrainTile& desired = missingOrStaleDesired[index];
            builtTiles[index] = compileTerrainTile(desired.boundsKey, targetRevision, desired.lodContext, explorer,
                                                   relief, planetRadiusMeters);
        };
        if (workQueue != nullptr && buildCount > 1U) {
            workQueue->runBatch(buildCount, compileSingleTile);
        } else {
            for (std::size_t index = 0U; index < buildCount; ++index) {
                compileSingleTile(index);
            }
        }
        for (std::size_t index = 0U; index < buildCount; ++index) {
            const TerrainTileBoundsKey boundsKey = missingOrStaleDesired[index].boundsKey;
            tileCacheInOut.insert_or_assign(
                boundsKey, CachedTerrainTileEntry{
                               .tile = std::make_shared<CompiledTerrainTile>(std::move(builtTiles[index])),
                               .lastUsedFrame = currentFrameNumber,
                           });
        }
        detail::evictLeastRecentlyUsedCpuCacheEntries(tileCacheInOut);
        tileBakeMillisecondsOut =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - bakeStarted).count();
    } else {
        initialWarmupCompletedInOut = true;
    }

    uploadCandidatesOut.reserve(prioritizedDesired.size());
    for (const DesiredTerrainTile& desired : prioritizedDesired) {
        const auto cacheIterator = tileCacheInOut.find(desired.boundsKey);
        if (cacheIterator == tileCacheInOut.end() || !cacheIterator->second.tile ||
            cacheIterator->second.tile->cpuGeometryReleasedAfterUpload) {
            continue;
        }
        const auto gpuIterator = gpuArenas.residentTiles.find(desired.boundsKey);
        const bool gpuMatchesCached =
            gpuIterator != gpuArenas.residentTiles.end() && gpuIterator->second.atomicallyResident &&
            gpuIterator->second.contentRevision == cacheIterator->second.tile->contentRevision;
        if (!gpuMatchesCached) {
            uploadCandidatesOut.push_back(cacheIterator->second.tile);
        }
    }
}

} // namespace derivean::render::terrainTileManager
