#include "terrain-tile-manager/fn/ResolveActiveTerrainTiles.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/CompileTerrainTile.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager {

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
    std::size_t& remainingUnbuiltTileCountOut) {
    desiredCameraTilesOut.clear();
    desiredShadowOnlyTilesOut.clear();
    uploadCandidatesOut.clear();
    hotTileKeysOut.clear();
    remainingUnbuiltTileCountOut = 0U;

    const double yawRadians = engine::surfaceExplorer::surfaceChartYawRadians(explorer);
    const glm::dvec2 forwardChartDirection{std::sin(yawRadians), -std::cos(yawRadians)};
    const double volumetricPromoteRadius = volumetricBandMaximumDistanceMeters * bandHysteresisPromoteScale;
    const double volumetricDemoteRadius = volumetricBandMaximumDistanceMeters * bandHysteresisDemoteScale;
    const double meshletDemoteRadius = surfaceMeshletMaximumDistanceMeters * bandHysteresisDemoteScale;

    TerrainTileBoundsSet seenCameraBounds;
    seenCameraBounds.reserve(culledVisibleChunks.size() * 2U + 16U);
    desiredCameraTilesOut.reserve(culledVisibleChunks.size());

    for (const glm::vec4& chunkHeader : culledVisibleChunks) {
        const auto westMeters = static_cast<std::int32_t>(std::lround(chunkHeader.x));
        const auto northMeters = static_cast<std::int32_t>(std::lround(chunkHeader.y));
        const auto edgeMeters = static_cast<std::int32_t>(std::lround(chunkHeader.z));
        if (edgeMeters < meshletMinimumTileEdgeMeters || edgeMeters > meshletMaximumTileEdgeMeters) {
            continue;
        }
        const TerrainTileBoundsKey boundsKey{westMeters, northMeters, edgeMeters};
        if (!seenCameraBounds.insert(boundsKey).second) {
            continue;
        }
        const double minimumEast = static_cast<double>(westMeters);
        const double maximumEast = minimumEast + static_cast<double>(edgeMeters);
        const double minimumSouth = static_cast<double>(northMeters);
        const double maximumSouth = minimumSouth + static_cast<double>(edgeMeters);
        const double horizontalDistance = detail::computeHorizontalTileDistanceMeters(
            explorer.chartMeters, minimumEast, maximumEast, minimumSouth, maximumSouth);
        if (horizonRingActive &&
            detail::isStrictlyOutsideHorizonInnerSquare(minimumEast, maximumEast, minimumSouth, maximumSouth,
                                                        horizonRingCenterMeters, horizonRingInnerHalfExtentMeters)) {
            continue;
        }
        const auto historyIterator = previousRepresentationByBoundsInOut.find(boundsKey);
        if (!horizonRingActive) {
            const double outerCutoff = historyIterator != previousRepresentationByBoundsInOut.end()
                                           ? meshletDemoteRadius
                                           : surfaceMeshletMaximumDistanceMeters;
            if (horizontalDistance >= outerCutoff) {
                continue;
            }
        }
        const bool volumetricEdgeEligible =
            edgeMeters >= volumetricMinimumTileEdgeMeters && edgeMeters <= volumetricMaximumTileEdgeMeters;
        TerrainTileRepresentationKind desiredKind = TerrainTileRepresentationKind::SurfaceMeshlet;
        if (historyIterator == previousRepresentationByBoundsInOut.end()) {
            desiredKind = (volumetricEdgeEligible && horizontalDistance < volumetricBandMaximumDistanceMeters)
                              ? TerrainTileRepresentationKind::VolumetricDualContouring
                              : TerrainTileRepresentationKind::SurfaceMeshlet;
        } else if (historyIterator->second == TerrainTileRepresentationKind::VolumetricDualContouring) {
            desiredKind = (volumetricEdgeEligible && horizontalDistance <= volumetricDemoteRadius)
                              ? TerrainTileRepresentationKind::VolumetricDualContouring
                              : TerrainTileRepresentationKind::SurfaceMeshlet;
        } else {
            desiredKind = (volumetricEdgeEligible && horizontalDistance < volumetricPromoteRadius)
                              ? TerrainTileRepresentationKind::VolumetricDualContouring
                              : TerrainTileRepresentationKind::SurfaceMeshlet;
        }
        previousRepresentationByBoundsInOut.insert_or_assign(boundsKey, desiredKind);

        const TerrainTileKey tileKey{
            .westMeters = westMeters,
            .northMeters = northMeters,
            .edgeMeters = edgeMeters,
            .representationKind = desiredKind,
            .sourceMatterRevision = frameIdentity.sourceMatterRevision,
            .liveOverlayRevision = frameIdentity.liveOverlayRevision,
        };
        desiredCameraTilesOut.push_back(DesiredTerrainTile{
            .key = tileKey,
            .horizontalDistanceMeters = horizontalDistance,
            .streamPriorityDistanceMeters = detail::computeStreamPriorityDistanceMeters(
                boundsKey, horizontalDistance, explorer.chartMeters, forwardChartDirection, true),
            .isCameraVisible = true,
        });
    }

    if (previousRepresentationByBoundsInOut.size() > terrainTileMaximumTrackedRepresentationEntries) {
        std::erase_if(previousRepresentationByBoundsInOut, [&](const auto& entry) noexcept {
            return !seenCameraBounds.contains(entry.first);
        });
    }

    for (const engine::surfaceExplorer::SurfaceChunk& chunk : stream.chunks) {
        if (chunk.edgeMeters < volumetricMinimumTileEdgeMeters || chunk.edgeMeters > volumetricMaximumTileEdgeMeters) {
            continue;
        }
        const TerrainTileBoundsKey boundsKey{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
        if (seenCameraBounds.contains(boundsKey)) {
            continue;
        }
        const double minimumEast = static_cast<double>(chunk.westMeters);
        const double minimumSouth = static_cast<double>(chunk.northMeters);
        const double edgeDouble = static_cast<double>(chunk.edgeMeters);
        const double horizontalDistance = detail::computeHorizontalTileDistanceMeters(
            explorer.chartMeters, minimumEast, minimumEast + edgeDouble, minimumSouth, minimumSouth + edgeDouble);
        if (horizontalDistance >= volumetricBandMaximumDistanceMeters) {
            continue;
        }
        const TerrainTileKey shadowKey{
            .westMeters = chunk.westMeters,
            .northMeters = chunk.northMeters,
            .edgeMeters = chunk.edgeMeters,
            .representationKind = TerrainTileRepresentationKind::VolumetricDualContouring,
            .sourceMatterRevision = frameIdentity.sourceMatterRevision,
            .liveOverlayRevision = frameIdentity.liveOverlayRevision,
        };
        desiredShadowOnlyTilesOut.push_back(DesiredTerrainTile{
            .key = shadowKey,
            .horizontalDistanceMeters = horizontalDistance,
            .streamPriorityDistanceMeters = detail::computeStreamPriorityDistanceMeters(
                boundsKey, horizontalDistance, explorer.chartMeters, forwardChartDirection, false),
            .isCameraVisible = false,
        });
    }

    std::vector<DesiredTerrainTile> prioritizedDesired;
    prioritizedDesired.reserve(desiredCameraTilesOut.size() + desiredShadowOnlyTilesOut.size());
    prioritizedDesired.insert(prioritizedDesired.end(), desiredCameraTilesOut.begin(), desiredCameraTilesOut.end());
    prioritizedDesired.insert(prioritizedDesired.end(), desiredShadowOnlyTilesOut.begin(),
                              desiredShadowOnlyTilesOut.end());
    std::sort(prioritizedDesired.begin(), prioritizedDesired.end(),
              [](const DesiredTerrainTile& left, const DesiredTerrainTile& right) noexcept {
                  if (left.streamPriorityDistanceMeters != right.streamPriorityDistanceMeters) {
                      return left.streamPriorityDistanceMeters < right.streamPriorityDistanceMeters;
                  }
                  return left.key < right.key;
              });

    std::vector<TerrainTileKey> missingKeys;
    missingKeys.reserve(prioritizedDesired.size());
    for (const DesiredTerrainTile& desired : prioritizedDesired) {
        hotTileKeysOut.insert(desired.key);
        if (const auto cacheIterator = tileCacheInOut.find(desired.key); cacheIterator != tileCacheInOut.end()) {
            cacheIterator->second.lastUsedFrame = currentFrameNumber;
        } else {
            missingKeys.push_back(desired.key);
        }
    }

    if (!missingKeys.empty()) {
        const std::size_t frameBuildBudget =
            allowProgressiveStreaming
                ? static_cast<std::size_t>(initialWarmupCompletedInOut ? terrainTileSteadyBuildBudgetPerFrame
                                                                       : terrainTileWarmupBuildBudgetPerFrame)
                : missingKeys.size();
        const std::size_t buildCount = std::min(missingKeys.size(), frameBuildBudget);
        remainingUnbuiltTileCountOut = missingKeys.size() - buildCount;
        std::vector<CompiledTerrainTile> builtTiles(buildCount);
        const auto compileSingleTile = [&](std::size_t index) {
            builtTiles[index] = compileTerrainTile(missingKeys[index], explorer, relief, planetRadiusMeters);
        };
        if (workQueue != nullptr && buildCount > 1U) {
            workQueue->runBatch(buildCount, compileSingleTile);
        } else {
            for (std::size_t index = 0U; index < buildCount; ++index) {
                compileSingleTile(index);
            }
        }
        for (std::size_t index = 0U; index < buildCount; ++index) {
            tileCacheInOut.insert_or_assign(
                missingKeys[index],
                CachedTerrainTileEntry{
                    .tile = std::make_shared<CompiledTerrainTile>(std::move(builtTiles[index])),
                    .lastUsedFrame = currentFrameNumber,
                });
        }
        detail::evictLeastRecentlyUsedCpuCacheEntries(tileCacheInOut);
    } else {
        initialWarmupCompletedInOut = true;
    }

    uploadCandidatesOut.reserve(prioritizedDesired.size());
    for (const DesiredTerrainTile& desired : prioritizedDesired) {
        const auto cacheIterator = tileCacheInOut.find(desired.key);
        if (cacheIterator == tileCacheInOut.end() || !cacheIterator->second.tile) {
            continue;
        }
        const auto gpuIterator = gpuArenas.residentTiles.find(desired.key);
        if (gpuIterator == gpuArenas.residentTiles.end() || !gpuIterator->second.atomicallyResident) {
            uploadCandidatesOut.push_back(cacheIterator->second.tile);
        }
    }
}

} // namespace derivean::render::terrainTileManager
