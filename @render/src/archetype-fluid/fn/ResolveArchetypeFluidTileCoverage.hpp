#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

struct RequestedFluidChunkEntry {
    ArchetypeFluidTileKey key{};
    std::uint8_t coarseEdgesMask = 0U;
};

struct CachedFluidTileEntry {
    std::shared_ptr<const CompiledArchetypeFluidTile> tile;
    std::uint64_t lastUsedFrame = 0U;
};

using ArchetypeFluidTileCacheMap =
    std::unordered_map<ArchetypeFluidTileKey, CachedFluidTileEntry, ArchetypeFluidTileKeyHash>;

struct ResolvedDrawableFluidTile {
    ArchetypeFluidTileKey key{};
    std::uint32_t firstVertex = 0U;
    std::uint8_t requestedCoarseEdgesMask = 0U;
    bool isFallbackTile = false;
};

[[nodiscard]] constexpr std::int32_t snapFluidCoordinateDown(std::int32_t coordinateMeters,
                                                             std::int32_t edgeMeters) noexcept {
    const std::int32_t remainder = coordinateMeters % edgeMeters;
    return remainder < 0 ? (coordinateMeters - remainder - edgeMeters) : (coordinateMeters - remainder);
}

[[nodiscard]] inline bool tileBoundsContainedIn(const ArchetypeFluidBoundsKey& inner,
                                                const ArchetypeFluidBoundsKey& outer) noexcept {
    return inner.edgeMeters < outer.edgeMeters && inner.westMeters >= outer.westMeters &&
           inner.westMeters < outer.westMeters + outer.edgeMeters && inner.northMeters >= outer.northMeters &&
           inner.northMeters < outer.northMeters + outer.edgeMeters;
}

[[nodiscard]] inline bool isOpaqueTileExcluded(const ArchetypeFluidTileKey& key,
                                               std::span<const glm::ivec3> excludedOpaqueTileBounds) noexcept {
    if (excludedOpaqueTileBounds.empty()) {
        return false;
    }
    const glm::ivec3 bounds{key.westMeters, key.northMeters, key.edgeMeters};
    return std::find(excludedOpaqueTileBounds.begin(), excludedOpaqueTileBounds.end(), bounds) !=
           excludedOpaqueTileBounds.end();
}

[[nodiscard]] inline bool isTileReadyInCacheAndArena(
    const ArchetypeFluidTileKey& key, ArchetypeFluidTileCacheMap& tileCache, TileFluidGpuArenaState& opaqueArena,
    TileFluidGpuArenaState& translucentArena, std::span<const glm::ivec3> excludedOpaqueTileBounds,
    std::uint64_t frameCounter, ArchetypeFluidPassKind& passKindOut, std::uint32_t& firstVertexOut) noexcept {
    const auto cacheIterator = tileCache.find(key);
    if (cacheIterator == tileCache.end() || !cacheIterator->second.tile) {
        return false;
    }
    cacheIterator->second.lastUsedFrame = frameCounter;
    const CompiledArchetypeFluidTile& tile = *cacheIterator->second.tile;
    if (!tile.hasFluid || tile.passKind == ArchetypeFluidPassKind::Empty ||
        (tile.passKind == ArchetypeFluidPassKind::Opaque && isOpaqueTileExcluded(key, excludedOpaqueTileBounds))) {
        passKindOut = ArchetypeFluidPassKind::Empty;
        return true;
    }
    TileFluidGpuArenaState& targetArena =
        tile.passKind == ArchetypeFluidPassKind::Opaque ? opaqueArena : translucentArena;
    const auto slotIterator = targetArena.residentSlots.find(key);
    if (slotIterator == targetArena.residentSlots.end()) {
        return false;
    }
    slotIterator->second.lastUsedFrame = frameCounter;
    passKindOut = tile.passKind;
    firstVertexOut = slotIterator->second.firstVertex;
    return true;
}

inline void appendResolvedTileByPassKind(ArchetypeFluidPassKind passKind, const ResolvedDrawableFluidTile& resolved,
                                         std::vector<ResolvedDrawableFluidTile>& opaqueTilesOut,
                                         std::vector<ResolvedDrawableFluidTile>& translucentTilesOut) {
    if (passKind == ArchetypeFluidPassKind::Opaque) {
        opaqueTilesOut.push_back(resolved);
    } else if (passKind == ArchetypeFluidPassKind::Translucent) {
        translucentTilesOut.push_back(resolved);
    }
}

inline bool collectResidentDescendantsRecursive(
    const ArchetypeFluidTileKey& parentKey, int remainingDepth, ArchetypeFluidTileCacheMap& tileCache,
    TileFluidGpuArenaState& opaqueArena, TileFluidGpuArenaState& translucentArena,
    std::span<const glm::ivec3> excludedOpaqueTileBounds, std::uint64_t frameCounter,
    std::vector<ResolvedDrawableFluidTile>& opaqueDescendantsOut,
    std::vector<ResolvedDrawableFluidTile>& translucentDescendantsOut) {
    if (remainingDepth <= 0 || parentKey.edgeMeters < 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
        return false;
    }
    const std::int32_t childEdgeMeters = parentKey.edgeMeters / 2;
    const std::size_t initialOpaqueCount = opaqueDescendantsOut.size();
    const std::size_t initialTranslucentCount = translucentDescendantsOut.size();
    for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
        for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
            ArchetypeFluidTileKey childKey = parentKey;
            childKey.westMeters = parentKey.westMeters + eastQuadrant * childEdgeMeters;
            childKey.northMeters = parentKey.northMeters + southQuadrant * childEdgeMeters;
            childKey.edgeMeters = childEdgeMeters;
            ArchetypeFluidPassKind childPassKind = ArchetypeFluidPassKind::Empty;
            std::uint32_t childFirstVertex = 0U;
            if (isTileReadyInCacheAndArena(childKey, tileCache, opaqueArena, translucentArena, excludedOpaqueTileBounds,
                                           frameCounter, childPassKind, childFirstVertex)) {
                appendResolvedTileByPassKind(childPassKind, {childKey, childFirstVertex, 0U, true},
                                             opaqueDescendantsOut, translucentDescendantsOut);
            } else if (!collectResidentDescendantsRecursive(childKey, remainingDepth - 1, tileCache, opaqueArena,
                                                            translucentArena, excludedOpaqueTileBounds, frameCounter,
                                                            opaqueDescendantsOut, translucentDescendantsOut)) {
                opaqueDescendantsOut.resize(initialOpaqueCount);
                translucentDescendantsOut.resize(initialTranslucentCount);
                return false;
            }
        }
    }
    return true;
}

inline void finalizeStitchedFluidBatches(
    std::vector<ResolvedDrawableFluidTile>& resolvedTiles,
    const std::vector<ArchetypeFluidBoundsKey>& promotedAncestorBounds,
    const std::array<FluidStitchedIndexRange, archetypeFluidCoarseEdgeVariantCount>& variantRanges,
    std::vector<TileFluidDrawBatch>& drawBatchesOut) {
    drawBatchesOut.clear();
    if (resolvedTiles.empty()) {
        return;
    }
    std::unordered_set<ArchetypeFluidBoundsKey, ArchetypeFluidBoundsKeyHash> drawnBoundsSet;
    drawnBoundsSet.reserve(resolvedTiles.size() * 2U + 16U);
    std::vector<ResolvedDrawableFluidTile> filteredTiles;
    filteredTiles.reserve(resolvedTiles.size());
    for (const ResolvedDrawableFluidTile& candidate : resolvedTiles) {
        const ArchetypeFluidBoundsKey bounds{candidate.key.westMeters, candidate.key.northMeters,
                                             candidate.key.edgeMeters};
        const bool suppressed = std::any_of(promotedAncestorBounds.begin(), promotedAncestorBounds.end(),
                                            [&](const ArchetypeFluidBoundsKey& ancestor) noexcept {
                                                return tileBoundsContainedIn(bounds, ancestor);
                                            });
        if (!suppressed && drawnBoundsSet.insert(bounds).second) {
            filteredTiles.push_back(candidate);
        }
    }

    drawBatchesOut.reserve(filteredTiles.size());
    for (const ResolvedDrawableFluidTile& tile : filteredTiles) {
        const std::int32_t west = tile.key.westMeters;
        const std::int32_t north = tile.key.northMeters;
        const std::int32_t edge = tile.key.edgeMeters;
        const std::int32_t coarseEdge = edge * 2;
        const std::int32_t halfEdge = edge / 2;
        std::uint8_t effectiveMask = tile.isFallbackTile ? 0U : (tile.requestedCoarseEdgesMask & 0x0FU);
        struct CardinalProbe {
            std::int32_t probeEast, probeNorth, sameWest, sameNorth;
            std::uint8_t edgeBit;
        };
        const std::array<CardinalProbe, 4U> probes{{
            {west - 1, north + halfEdge, west - edge, north, engine::surfaceExplorer::westCoarseEdge},
            {west + edge, north + halfEdge, west + edge, north, engine::surfaceExplorer::eastCoarseEdge},
            {west + halfEdge, north - 1, west, north - edge, engine::surfaceExplorer::northCoarseEdge},
            {west + halfEdge, north + edge, west, north + edge, engine::surfaceExplorer::southCoarseEdge},
        }};
        for (const CardinalProbe& probe : probes) {
            if (drawnBoundsSet.contains({probe.sameWest, probe.sameNorth, edge})) {
                effectiveMask = static_cast<std::uint8_t>(effectiveMask & ~probe.edgeBit);
            } else if (drawnBoundsSet.contains({snapFluidCoordinateDown(probe.probeEast, coarseEdge),
                                                snapFluidCoordinateDown(probe.probeNorth, coarseEdge), coarseEdge})) {
                effectiveMask = static_cast<std::uint8_t>(effectiveMask | probe.edgeBit);
            }
        }
        const FluidStitchedIndexRange& range = variantRanges[effectiveMask & 0x0FU];
        if (range.indexCount >= 3U) {
            drawBatchesOut.push_back(TileFluidDrawBatch{tile.firstVertex, range.firstIndex, range.indexCount});
        }
    }
}

inline void resolveZeroHoleFluidDrawBatches(
    std::span<const RequestedFluidChunkEntry> requestedChunks, ArchetypeFluidTileCacheMap& tileCache,
    TileFluidGpuArenaState& opaqueArena, TileFluidGpuArenaState& translucentArena,
    std::span<const glm::ivec3> excludedOpaqueTileBounds, std::uint64_t frameCounter,
    const std::array<FluidStitchedIndexRange, archetypeFluidCoarseEdgeVariantCount>& variantRanges,
    std::vector<TileFluidDrawBatch>& opaqueBatchesOut, std::vector<TileFluidDrawBatch>& translucentBatchesOut) {
    opaqueBatchesOut.clear();
    translucentBatchesOut.clear();
    std::vector<ResolvedDrawableFluidTile> opaqueTiles;
    std::vector<ResolvedDrawableFluidTile> translucentTiles;
    std::vector<ArchetypeFluidBoundsKey> promotedOpaqueAncestors;
    std::vector<ArchetypeFluidBoundsKey> promotedTranslucentAncestors;
    opaqueTiles.reserve(requestedChunks.size());
    translucentTiles.reserve(requestedChunks.size());

    for (const RequestedFluidChunkEntry& entry : requestedChunks) {
        ArchetypeFluidPassKind passKind = ArchetypeFluidPassKind::Empty;
        std::uint32_t firstVertex = 0U;
        if (isTileReadyInCacheAndArena(entry.key, tileCache, opaqueArena, translucentArena, excludedOpaqueTileBounds,
                                       frameCounter, passKind, firstVertex)) {
            appendResolvedTileByPassKind(passKind, {entry.key, firstVertex, entry.coarseEdgesMask, false}, opaqueTiles,
                                         translucentTiles);
            continue;
        }
        if (collectResidentDescendantsRecursive(entry.key, 2, tileCache, opaqueArena, translucentArena,
                                                excludedOpaqueTileBounds, frameCounter, opaqueTiles,
                                                translucentTiles)) {
            continue;
        }
        std::int32_t ancestorEdge = entry.key.edgeMeters;
        for (int level = 0; level < 4 && ancestorEdge < engine::surfaceExplorer::maximumSurfaceChunkEdgeMeters; ++level) {
            ancestorEdge *= 2;
            ArchetypeFluidTileKey ancestorKey = entry.key;
            ancestorKey.westMeters = snapFluidCoordinateDown(entry.key.westMeters, ancestorEdge);
            ancestorKey.northMeters = snapFluidCoordinateDown(entry.key.northMeters, ancestorEdge);
            ancestorKey.edgeMeters = ancestorEdge;
            if (!isTileReadyInCacheAndArena(ancestorKey, tileCache, opaqueArena, translucentArena,
                                            excludedOpaqueTileBounds, frameCounter, passKind, firstVertex)) {
                continue;
            }
            appendResolvedTileByPassKind(passKind, {ancestorKey, firstVertex, 0U, true}, opaqueTiles, translucentTiles);
            const ArchetypeFluidBoundsKey ancestorBounds{ancestorKey.westMeters, ancestorKey.northMeters, ancestorEdge};
            if (passKind == ArchetypeFluidPassKind::Opaque) {
                promotedOpaqueAncestors.push_back(ancestorBounds);
            } else if (passKind == ArchetypeFluidPassKind::Translucent) {
                promotedTranslucentAncestors.push_back(ancestorBounds);
            }
            break;
        }
    }

    finalizeStitchedFluidBatches(opaqueTiles, promotedOpaqueAncestors, variantRanges, opaqueBatchesOut);
    finalizeStitchedFluidBatches(translucentTiles, promotedTranslucentAncestors, variantRanges, translucentBatchesOut);
}

} // namespace derivean::render::archetypeFluid::detail
