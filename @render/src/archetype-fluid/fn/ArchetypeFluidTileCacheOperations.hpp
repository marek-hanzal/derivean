#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"
#include "archetype-fluid/fn/ResolveArchetypeFluidTileCoverage.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

inline void synchronizeFluidFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
                                          std::uint64_t landingGeneration,
                                          ArchetypeFluidFrameIdentity& activeFrameIdentityInOut,
                                          ArchetypeFluidTileCacheMap& tileCache, TileFluidGpuArenaState& opaqueArena,
                                          TileFluidGpuArenaState& translucentArena,
                                          bool& initialWarmupCompletedInOut) {
    const ArchetypeFluidFrameIdentity nextIdentity =
        makeArchetypeFluidFrameIdentity(explorer, relief, radiusMeters, landingGeneration);
    if (activeFrameIdentityInOut.initialized && nextIdentity == activeFrameIdentityInOut) {
        return;
    }
    const bool chartBasisChanged =
        !activeFrameIdentityInOut.initialized || activeFrameIdentityInOut.eastAxis != nextIdentity.eastAxis ||
        activeFrameIdentityInOut.upAxis != nextIdentity.upAxis ||
        activeFrameIdentityInOut.southAxis != nextIdentity.southAxis ||
        activeFrameIdentityInOut.planetRadiusMeters != nextIdentity.planetRadiusMeters ||
        activeFrameIdentityInOut.landingGeneration != nextIdentity.landingGeneration ||
        activeFrameIdentityInOut.sourceRunIdentity != nextIdentity.sourceRunIdentity;
    if (chartBasisChanged) {
        tileCache.clear();
        invalidateTileFluidGpuArena(opaqueArena);
        invalidateTileFluidGpuArena(translucentArena);
        initialWarmupCompletedInOut = false;
    }
    activeFrameIdentityInOut = nextIdentity;
}

inline void evictStaleFluidTileCacheEntries(ArchetypeFluidTileCacheMap& tileCache) {
    if (tileCache.size() <= archetypeFluidMaximumCachedTiles) {
        return;
    }
    std::vector<std::pair<std::uint64_t, ArchetypeFluidTileKey>> agedKeys;
    agedKeys.reserve(tileCache.size());
    for (const auto& [key, entry] : tileCache) {
        agedKeys.emplace_back(entry.lastUsedFrame, key);
    }
    const std::size_t removeCount = tileCache.size() - archetypeFluidMaximumCachedTiles;
    std::nth_element(agedKeys.begin(), agedKeys.begin() + static_cast<std::ptrdiff_t>(removeCount), agedKeys.end(),
                     [](const auto& left, const auto& right) noexcept {
                         return left.first < right.first;
                     });
    for (std::size_t index = 0U; index < removeCount; ++index) {
        tileCache.erase(agedKeys[index].second);
    }
}

[[nodiscard]] inline double computeFluidTileHorizontalDistanceMeters(glm::dvec2 observerChartMeters,
                                                                     const ArchetypeFluidTileKey& key) noexcept {
    const double minimumEast = static_cast<double>(key.westMeters);
    const double maximumEast = minimumEast + static_cast<double>(key.edgeMeters);
    const double minimumSouth = static_cast<double>(key.northMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(key.edgeMeters);
    const double deltaEast = std::max({minimumEast - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEast});
    const double deltaSouth =
        std::max({minimumSouth - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouth});
    return std::hypot(deltaEast, deltaSouth);
}

inline void retainCachedFallbackTileForUpload(
    const ArchetypeFluidTileKey& missingKey, ArchetypeFluidTileCacheMap& tileCache, std::uint64_t frameCounter,
    std::unordered_set<ArchetypeFluidTileKey, ArchetypeFluidTileKeyHash>& seenUploadKeys,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesOut,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeTranslucentTilesOut) {
    const auto pushTileIfNew = [&](const ArchetypeFluidTileKey& candidateKey, CachedFluidTileEntry& entry) {
        entry.lastUsedFrame = frameCounter;
        if (!entry.tile || !entry.tile->hasFluid || !seenUploadKeys.insert(candidateKey).second) {
            return;
        }
        if (entry.tile->passKind == ArchetypeFluidPassKind::Opaque) {
            activeOpaqueTilesOut.push_back(entry.tile);
        } else if (entry.tile->passKind == ArchetypeFluidPassKind::Translucent) {
            activeTranslucentTilesOut.push_back(entry.tile);
        }
    };

    if (missingKey.edgeMeters >= 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
        const std::int32_t childEdge = missingKey.edgeMeters / 2;
        bool allChildrenCached = true;
        for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
            for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
                ArchetypeFluidTileKey childKey = missingKey;
                childKey.westMeters = missingKey.westMeters + eastQuadrant * childEdge;
                childKey.northMeters = missingKey.northMeters + southQuadrant * childEdge;
                childKey.edgeMeters = childEdge;
                if (const auto childIterator = tileCache.find(childKey); childIterator != tileCache.end()) {
                    pushTileIfNew(childKey, childIterator->second);
                } else {
                    allChildrenCached = false;
                }
            }
        }
        if (allChildrenCached) {
            return;
        }
    }

    std::int32_t ancestorEdge = missingKey.edgeMeters;
    for (int level = 0; level < 4; ++level) {
        if (ancestorEdge >= engine::surfaceExplorer::maximumSurfaceChunkEdgeMeters) {
            break;
        }
        ancestorEdge *= 2;
        ArchetypeFluidTileKey ancestorKey = missingKey;
        ancestorKey.westMeters = snapFluidCoordinateDown(missingKey.westMeters, ancestorEdge);
        ancestorKey.northMeters = snapFluidCoordinateDown(missingKey.northMeters, ancestorEdge);
        ancestorKey.edgeMeters = ancestorEdge;
        if (const auto ancestorIterator = tileCache.find(ancestorKey); ancestorIterator != tileCache.end()) {
            pushTileIfNew(ancestorKey, ancestorIterator->second);
            return;
        }
    }
}

inline void planAndBuildVisibleArchetypeFluidTiles(
    std::span<const engine::surfaceExplorer::SurfaceChunk> visibleChunks,
    const ArchetypeFluidFrameIdentity& frameIdentity, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t frameCounter, bool& initialWarmupCompletedInOut,
    ArchetypeFluidTileCacheMap& tileCache, std::vector<RequestedFluidChunkEntry>& requestedChunksScratch,
    std::vector<ArchetypeFluidTileKey>& missingKeysScratch,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesOut,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeTranslucentTilesOut,
    std::size_t& remainingUnbuiltTileCountOut) {
    requestedChunksScratch.clear();
    missingKeysScratch.clear();
    requestedChunksScratch.reserve(visibleChunks.size());

    std::unordered_set<ArchetypeFluidTileKey, ArchetypeFluidTileKeyHash> seenRequestedKeys;
    seenRequestedKeys.reserve(visibleChunks.size() * 2U + 16U);
    for (const engine::surfaceExplorer::SurfaceChunk& chunk : visibleChunks) {
        if (chunk.edgeMeters <= 0) {
            continue;
        }
        const ArchetypeFluidTileKey key =
            makeArchetypeFluidTileKey(chunk, frameIdentity.sourceMatterRevision, frameIdentity.liveOverlayRevision);
        if (!seenRequestedKeys.insert(key).second) {
            continue;
        }
        requestedChunksScratch.push_back(RequestedFluidChunkEntry{key, chunk.coarseEdges});
        if (const auto iterator = tileCache.find(key); iterator != tileCache.end()) {
            iterator->second.lastUsedFrame = frameCounter;
        } else {
            missingKeysScratch.push_back(key);
        }
    }

    const auto isTileKeyCloserToCamera = [&](const ArchetypeFluidTileKey& left,
                                             const ArchetypeFluidTileKey& right) noexcept {
        const double leftDistance = computeFluidTileHorizontalDistanceMeters(explorer.chartMeters, left);
        const double rightDistance = computeFluidTileHorizontalDistanceMeters(explorer.chartMeters, right);
        if (leftDistance != rightDistance) {
            return leftDistance < rightDistance;
        }
        return std::tie(left.edgeMeters, left.northMeters, left.westMeters) <
               std::tie(right.edgeMeters, right.northMeters, right.westMeters);
    };

    if (!missingKeysScratch.empty()) {
        std::sort(missingKeysScratch.begin(), missingKeysScratch.end(), isTileKeyCloserToCamera);
        const std::size_t frameBuildBudget =
            allowProgressiveStreaming
                ? (initialWarmupCompletedInOut ? archetypeFluidSteadyBuildBudgetPerFrame
                                               : archetypeFluidWarmupBuildBudgetPerFrame)
                : missingKeysScratch.size();
        const std::size_t buildCount = std::min(missingKeysScratch.size(), frameBuildBudget);
        remainingUnbuiltTileCountOut = missingKeysScratch.size() - buildCount;
        std::vector<CompiledArchetypeFluidTile> builtTiles(buildCount);
        const auto buildSingleTile = [&](std::size_t tileIndex) {
            builtTiles[tileIndex] =
                buildArchetypeFluidTile(missingKeysScratch[tileIndex], explorer, relief, radiusMeters);
        };
        if (workQueue != nullptr && buildCount > 1U) {
            workQueue->runBatch(buildCount, buildSingleTile);
        } else {
            for (std::size_t tileIndex = 0U; tileIndex < buildCount; ++tileIndex) {
                buildSingleTile(tileIndex);
            }
        }
        for (std::size_t tileIndex = 0U; tileIndex < buildCount; ++tileIndex) {
            tileCache.insert_or_assign(
                missingKeysScratch[tileIndex],
                CachedFluidTileEntry{
                    .tile = std::make_shared<CompiledArchetypeFluidTile>(std::move(builtTiles[tileIndex])),
                    .lastUsedFrame = frameCounter,
                });
        }
        evictStaleFluidTileCacheEntries(tileCache);
    } else {
        initialWarmupCompletedInOut = true;
    }

    std::unordered_set<ArchetypeFluidTileKey, ArchetypeFluidTileKeyHash> seenUploadKeys;
    seenUploadKeys.reserve(requestedChunksScratch.size() * 2U + 32U);
    for (const RequestedFluidChunkEntry& entry : requestedChunksScratch) {
        const auto iterator = tileCache.find(entry.key);
        if (iterator == tileCache.end() || !iterator->second.tile) {
            retainCachedFallbackTileForUpload(entry.key, tileCache, frameCounter, seenUploadKeys, activeOpaqueTilesOut,
                                              activeTranslucentTilesOut);
            continue;
        }
        if (!iterator->second.tile->hasFluid || !seenUploadKeys.insert(entry.key).second) {
            continue;
        }
        if (iterator->second.tile->passKind == ArchetypeFluidPassKind::Opaque) {
            activeOpaqueTilesOut.push_back(iterator->second.tile);
        } else if (iterator->second.tile->passKind == ArchetypeFluidPassKind::Translucent) {
            activeTranslucentTilesOut.push_back(iterator->second.tile);
        }
    }

    const auto isCompiledTileCloserToCamera =
        [&](const std::shared_ptr<const CompiledArchetypeFluidTile>& left,
            const std::shared_ptr<const CompiledArchetypeFluidTile>& right) noexcept {
            return isTileKeyCloserToCamera(left->key, right->key);
        };
    std::sort(activeOpaqueTilesOut.begin(), activeOpaqueTilesOut.end(), isCompiledTileCloserToCamera);
    std::sort(activeTranslucentTilesOut.begin(), activeTranslucentTilesOut.end(), isCompiledTileCloserToCamera);
}

} // namespace derivean::render::archetypeFluid::detail
