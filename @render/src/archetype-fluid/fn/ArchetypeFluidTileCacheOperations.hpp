#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/ArchetypeFluidTileCacheRetention.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"
#include "archetype-fluid/fn/ExcludedArchetypeFluidBoundsIndex.hpp"
#include "archetype-fluid/fn/ResolveArchetypeFluidTileCoverage.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <tuple>
#include <unordered_set>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

inline void filterExcludedOpaqueFluidTiles(
    const ExcludedArchetypeFluidBoundsIndex& excludedOpaqueIndex,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesInOut) noexcept {
    if (excludedOpaqueIndex.empty() || activeOpaqueTilesInOut.empty()) {
        return;
    }
    std::erase_if(activeOpaqueTilesInOut, [&](const std::shared_ptr<const CompiledArchetypeFluidTile>& tile) noexcept {
        if (!tile) {
            return true;
        }
        const ArchetypeFluidBoundsKey boundsKey{tile->key.westMeters, tile->key.northMeters, tile->key.edgeMeters};
        return excludedOpaqueIndex.isOpaqueTileExcluded(boundsKey, *tile);
    });
}

inline void planAndBuildVisibleArchetypeFluidTiles(
    std::span<const engine::surfaceExplorer::SurfaceChunk> visibleChunks,
    const ArchetypeFluidFrameIdentity& frameIdentity, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t frameCounter, bool& initialWarmupCompletedInOut,
    ArchetypeFluidTileCacheMap& tileCache, TileFluidGpuArenaState& opaqueArena,
    TileFluidGpuArenaState& translucentArena, std::vector<RequestedFluidChunkEntry>& requestedChunksScratch,
    std::vector<ArchetypeFluidTileKey>& missingKeysScratch,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesOut,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeTranslucentTilesOut,
    std::size_t& remainingUnbuiltTileCountOut) {
    requestedChunksScratch.clear();
    missingKeysScratch.clear();
    requestedChunksScratch.reserve(visibleChunks.size());

    std::unordered_set<ArchetypeFluidBoundsKey, ArchetypeFluidBoundsKeyHash> seenRequestedBounds;
    seenRequestedBounds.reserve(visibleChunks.size() * 2U + 16U);
    for (const engine::surfaceExplorer::SurfaceChunk& chunk : visibleChunks) {
        if (chunk.edgeMeters <= 0) {
            continue;
        }
        const ArchetypeFluidBoundsKey boundsKey{static_cast<std::int32_t>(chunk.westMeters),
                                                static_cast<std::int32_t>(chunk.northMeters),
                                                static_cast<std::int32_t>(chunk.edgeMeters)};
        if (!seenRequestedBounds.insert(boundsKey).second) {
            continue;
        }
        requestedChunksScratch.push_back(RequestedFluidChunkEntry{boundsKey, chunk.coarseEdges});
        const ArchetypeFluidTileKey targetKey =
            makeArchetypeFluidTileKey(chunk, frameIdentity.sourceMatterRevision, frameIdentity.liveOverlayRevision);
        if (const auto iterator = tileCache.find(boundsKey); iterator != tileCache.end() && iterator->second.tile) {
            iterator->second.lastUsedFrame = frameCounter;
            if (iterator->second.tile->key.sourceMatterRevision != targetKey.sourceMatterRevision ||
                iterator->second.tile->key.liveOverlayRevision != targetKey.liveOverlayRevision) {
                missingKeysScratch.push_back(targetKey);
            }
        } else {
            missingKeysScratch.push_back(targetKey);
        }
    }

    const auto isBoundsCloserToCamera = [&](const ArchetypeFluidBoundsKey& left,
                                            const ArchetypeFluidBoundsKey& right) noexcept {
        const double leftDistance = computeFluidTileHorizontalDistanceMeters(explorer.chartMeters, left);
        const double rightDistance = computeFluidTileHorizontalDistanceMeters(explorer.chartMeters, right);
        if (leftDistance != rightDistance) {
            return leftDistance < rightDistance;
        }
        return std::tie(left.edgeMeters, left.northMeters, left.westMeters) <
               std::tie(right.edgeMeters, right.northMeters, right.westMeters);
    };

    if (!missingKeysScratch.empty()) {
        std::sort(missingKeysScratch.begin(), missingKeysScratch.end(),
                  [&](const ArchetypeFluidTileKey& left, const ArchetypeFluidTileKey& right) noexcept {
                      return isBoundsCloserToCamera({left.westMeters, left.northMeters, left.edgeMeters},
                                                    {right.westMeters, right.northMeters, right.edgeMeters});
                  });
        const std::size_t frameBuildBudget =
            allowProgressiveStreaming ? (initialWarmupCompletedInOut ? archetypeFluidSteadyBuildBudgetPerFrame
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
            const ArchetypeFluidBoundsKey boundsKey{missingKeysScratch[tileIndex].westMeters,
                                                    missingKeysScratch[tileIndex].northMeters,
                                                    missingKeysScratch[tileIndex].edgeMeters};
            const ArchetypeFluidPassKind nextPassKind = builtTiles[tileIndex].passKind;
            if (nextPassKind != ArchetypeFluidPassKind::Opaque) {
                opaqueArena.residentSlots.erase(boundsKey);
            }
            if (nextPassKind != ArchetypeFluidPassKind::Translucent) {
                translucentArena.residentSlots.erase(boundsKey);
            }
            tileCache.insert_or_assign(
                boundsKey, CachedFluidTileEntry{
                               .tile = std::make_shared<CompiledArchetypeFluidTile>(std::move(builtTiles[tileIndex])),
                               .lastUsedFrame = frameCounter,
                           });
        }
        evictStaleFluidTileCacheEntries(tileCache);
    } else {
        initialWarmupCompletedInOut = true;
    }

    std::unordered_set<ArchetypeFluidBoundsKey, ArchetypeFluidBoundsKeyHash> seenUploadBounds;
    seenUploadBounds.reserve(requestedChunksScratch.size() * 2U + 32U);
    for (const RequestedFluidChunkEntry& entry : requestedChunksScratch) {
        const auto iterator = tileCache.find(entry.boundsKey);
        if (iterator == tileCache.end() || !iterator->second.tile) {
            retainCachedFallbackTileForUpload(entry.boundsKey, tileCache, frameCounter, seenUploadBounds,
                                              activeOpaqueTilesOut, activeTranslucentTilesOut);
            continue;
        }
        if (!iterator->second.tile->hasFluid || !seenUploadBounds.insert(entry.boundsKey).second) {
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
            return isBoundsCloserToCamera({left->key.westMeters, left->key.northMeters, left->key.edgeMeters},
                                          {right->key.westMeters, right->key.northMeters, right->key.edgeMeters});
        };
    std::sort(activeOpaqueTilesOut.begin(), activeOpaqueTilesOut.end(), isCompiledTileCloserToCamera);
    std::sort(activeTranslucentTilesOut.begin(), activeTranslucentTilesOut.end(), isCompiledTileCloserToCamera);
}

} // namespace derivean::render::archetypeFluid::detail
