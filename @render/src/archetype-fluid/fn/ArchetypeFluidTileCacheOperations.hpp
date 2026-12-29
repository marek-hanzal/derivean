#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidTile.hpp"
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
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

struct CachedFluidTileEntry {
    std::shared_ptr<const CompiledArchetypeFluidTile> tile;
    std::uint64_t lastUsedFrame = 0U;
};

using ArchetypeFluidTileCacheMap =
    std::unordered_map<ArchetypeFluidTileKey, CachedFluidTileEntry, ArchetypeFluidTileKeyHash>;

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

inline void planAndBuildVisibleArchetypeFluidTiles(
    std::span<const engine::surfaceExplorer::SurfaceChunk> visibleChunks,
    const ArchetypeFluidFrameIdentity& frameIdentity, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t frameCounter, bool& initialWarmupCompletedInOut,
    ArchetypeFluidTileCacheMap& tileCache, std::vector<ArchetypeFluidTileKey>& requestedKeysScratch,
    std::vector<ArchetypeFluidTileKey>& missingKeysScratch,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesOut,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeTranslucentTilesOut,
    std::size_t& remainingUnbuiltTileCountOut) {
    requestedKeysScratch.clear();
    missingKeysScratch.clear();
    requestedKeysScratch.reserve(visibleChunks.size());
    for (const engine::surfaceExplorer::SurfaceChunk& chunk : visibleChunks) {
        if (chunk.edgeMeters <= 0) {
            continue;
        }
        const ArchetypeFluidTileKey key =
            makeArchetypeFluidTileKey(chunk, frameIdentity.sourceMatterRevision, frameIdentity.liveOverlayRevision);
        requestedKeysScratch.push_back(key);
        if (const auto iterator = tileCache.find(key); iterator != tileCache.end()) {
            iterator->second.lastUsedFrame = frameCounter;
        } else {
            missingKeysScratch.push_back(key);
        }
    }

    if (!missingKeysScratch.empty()) {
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

    for (const ArchetypeFluidTileKey& key : requestedKeysScratch) {
        const auto iterator = tileCache.find(key);
        if (iterator == tileCache.end() || !iterator->second.tile || !iterator->second.tile->hasFluid) {
            continue;
        }
        if (iterator->second.tile->passKind == ArchetypeFluidPassKind::Opaque) {
            activeOpaqueTilesOut.push_back(iterator->second.tile);
        } else if (iterator->second.tile->passKind == ArchetypeFluidPassKind::Translucent) {
            activeTranslucentTilesOut.push_back(iterator->second.tile);
        }
    }
}

} // namespace derivean::render::archetypeFluid::detail
