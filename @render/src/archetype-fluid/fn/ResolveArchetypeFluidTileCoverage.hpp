#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/ExcludedArchetypeFluidBoundsIndex.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

struct RequestedFluidChunkEntry {
    ArchetypeFluidBoundsKey boundsKey{};
    std::uint8_t coarseEdgesMask = 0U;
};

struct CachedFluidTileEntry {
    std::shared_ptr<const CompiledArchetypeFluidTile> tile;
    std::uint64_t lastUsedFrame = 0U;
};

// Keyed strictly by spatial tile bounds so revision bumps retain resident tiles until rebuilt replacements arrive.
using ArchetypeFluidTileCacheMap =
    std::unordered_map<ArchetypeFluidBoundsKey, CachedFluidTileEntry, ArchetypeFluidBoundsKeyHash>;

struct ResolvedDrawableFluidTile {
    ArchetypeFluidBoundsKey boundsKey{};
    std::uint32_t firstVertex = 0U;
    std::uint8_t requestedCoarseEdgesMask = 0U;
    bool isFallbackTile = false;
};

[[nodiscard]] constexpr std::int32_t snapFluidCoordinateDown(std::int32_t coordinateMeters,
                                                             std::int32_t edgeMeters) noexcept {
    return snapExcludedFluidCoordinateDown(coordinateMeters, edgeMeters);
}

[[nodiscard]] inline bool tileBoundsContainedIn(const ArchetypeFluidBoundsKey& inner,
                                                const ArchetypeFluidBoundsKey& outer) noexcept {
    return inner.edgeMeters < outer.edgeMeters && inner.westMeters >= outer.westMeters &&
           inner.westMeters < outer.westMeters + outer.edgeMeters && inner.northMeters >= outer.northMeters &&
           inner.northMeters < outer.northMeters + outer.edgeMeters;
}

[[nodiscard]] inline bool isTileReadyInCacheAndArena(const ArchetypeFluidBoundsKey& boundsKey,
                                                     ArchetypeFluidTileCacheMap& tileCache,
                                                     TileFluidGpuArenaState& opaqueArena,
                                                     TileFluidGpuArenaState& translucentArena,
                                                     const ExcludedArchetypeFluidBoundsIndex& excludedOpaqueIndex,
                                                     std::uint64_t frameCounter, ArchetypeFluidPassKind& passKindOut,
                                                     std::uint32_t& firstVertexOut) noexcept {
    const auto cacheIterator = tileCache.find(boundsKey);
    if (cacheIterator == tileCache.end() || !cacheIterator->second.tile) {
        return false;
    }
    cacheIterator->second.lastUsedFrame = frameCounter;
    const CompiledArchetypeFluidTile& tile = *cacheIterator->second.tile;
    if (!tile.hasFluid || tile.passKind == ArchetypeFluidPassKind::Empty ||
        excludedOpaqueIndex.isOpaqueTileExcluded(boundsKey, tile)) {
        passKindOut = ArchetypeFluidPassKind::Empty;
        return true;
    }
    TileFluidGpuArenaState& targetArena =
        tile.passKind == ArchetypeFluidPassKind::Opaque ? opaqueArena : translucentArena;
    const auto slotIterator = targetArena.residentSlots.find(boundsKey);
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

inline bool collectResidentDescendantsRecursive(const ArchetypeFluidBoundsKey& parentBounds, int remainingDepth,
                                                ArchetypeFluidTileCacheMap& tileCache,
                                                TileFluidGpuArenaState& opaqueArena,
                                                TileFluidGpuArenaState& translucentArena,
                                                const ExcludedArchetypeFluidBoundsIndex& excludedOpaqueIndex,
                                                std::uint64_t frameCounter,
                                                std::vector<ResolvedDrawableFluidTile>& opaqueDescendantsOut,
                                                std::vector<ResolvedDrawableFluidTile>& translucentDescendantsOut) {
    if (remainingDepth <= 0 || parentBounds.edgeMeters < 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
        return false;
    }
    const std::int32_t childEdgeMeters = parentBounds.edgeMeters / 2;
    const std::size_t initialOpaqueCount = opaqueDescendantsOut.size();
    const std::size_t initialTranslucentCount = translucentDescendantsOut.size();
    for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
        for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
            const ArchetypeFluidBoundsKey childBounds{
                .westMeters = parentBounds.westMeters + eastQuadrant * childEdgeMeters,
                .northMeters = parentBounds.northMeters + southQuadrant * childEdgeMeters,
                .edgeMeters = childEdgeMeters,
            };
            ArchetypeFluidPassKind childPassKind = ArchetypeFluidPassKind::Empty;
            std::uint32_t childFirstVertex = 0U;
            if (isTileReadyInCacheAndArena(childBounds, tileCache, opaqueArena, translucentArena, excludedOpaqueIndex,
                                           frameCounter, childPassKind, childFirstVertex)) {
                appendResolvedTileByPassKind(childPassKind, {childBounds, childFirstVertex, 0U, true},
                                             opaqueDescendantsOut, translucentDescendantsOut);
            } else if (!collectResidentDescendantsRecursive(childBounds, remainingDepth - 1, tileCache, opaqueArena,
                                                            translucentArena, excludedOpaqueIndex, frameCounter,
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
        const ArchetypeFluidBoundsKey& bounds = candidate.boundsKey;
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
        const std::int32_t west = tile.boundsKey.westMeters;
        const std::int32_t north = tile.boundsKey.northMeters;
        const std::int32_t edge = tile.boundsKey.edgeMeters;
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
    const ExcludedArchetypeFluidBoundsIndex& excludedOpaqueIndex, std::uint64_t frameCounter,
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
        if (isTileReadyInCacheAndArena(entry.boundsKey, tileCache, opaqueArena, translucentArena, excludedOpaqueIndex,
                                       frameCounter, passKind, firstVertex)) {
            appendResolvedTileByPassKind(passKind, {entry.boundsKey, firstVertex, entry.coarseEdgesMask, false},
                                         opaqueTiles, translucentTiles);
            continue;
        }
        if (collectResidentDescendantsRecursive(entry.boundsKey, 2, tileCache, opaqueArena, translucentArena,
                                                excludedOpaqueIndex, frameCounter, opaqueTiles, translucentTiles)) {
            continue;
        }
        std::int32_t ancestorEdge = entry.boundsKey.edgeMeters;
        for (int level = 0; level < 4 && ancestorEdge < engine::surfaceExplorer::maximumSurfaceChunkEdgeMeters;
             ++level) {
            ancestorEdge *= 2;
            const ArchetypeFluidBoundsKey ancestorBounds{
                .westMeters = snapFluidCoordinateDown(entry.boundsKey.westMeters, ancestorEdge),
                .northMeters = snapFluidCoordinateDown(entry.boundsKey.northMeters, ancestorEdge),
                .edgeMeters = ancestorEdge,
            };
            if (!isTileReadyInCacheAndArena(ancestorBounds, tileCache, opaqueArena, translucentArena,
                                            excludedOpaqueIndex, frameCounter, passKind, firstVertex)) {
                continue;
            }
            appendResolvedTileByPassKind(passKind, {ancestorBounds, firstVertex, 0U, true}, opaqueTiles,
                                         translucentTiles);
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
