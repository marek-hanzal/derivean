#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <span>
#include <utility>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] constexpr std::int32_t snapCoordinateDown(std::int32_t coordinateMeters,
                                                        std::int32_t edgeMeters) noexcept {
    const std::int32_t remainder = coordinateMeters % edgeMeters;
    return remainder < 0 ? (coordinateMeters - remainder - edgeMeters) : (coordinateMeters - remainder);
}

[[nodiscard]] inline double computeHorizontalTileDistanceMeters(glm::dvec2 observerChartMeters,
                                                                double minimumEastMeters, double maximumEastMeters,
                                                                double minimumSouthMeters,
                                                                double maximumSouthMeters) noexcept {
    const double deltaEastMeters =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouthMeters =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEastMeters, deltaSouthMeters);
}

[[nodiscard]] inline double computeStreamPriorityDistanceMeters(const TerrainTileBoundsKey& boundsKey,
                                                                double horizontalDistanceMeters,
                                                                glm::dvec2 observerChartMeters,
                                                                glm::dvec2 forwardChartDirection,
                                                                bool isCameraVisible) noexcept {
    if (!isCameraVisible) {
        return horizontalDistanceMeters + 10'000.0;
    }
    const double halfEdge = 0.5 * static_cast<double>(boundsKey.edgeMeters);
    const double deltaEast = static_cast<double>(boundsKey.westMeters) + halfEdge - observerChartMeters.x;
    const double deltaSouth = static_cast<double>(boundsKey.northMeters) + halfEdge - observerChartMeters.y;
    const bool forwardHemisphere = horizontalDistanceMeters <= 48.0 ||
                                   deltaEast * forwardChartDirection.x + deltaSouth * forwardChartDirection.y >=
                                       -0.25 * std::hypot(deltaEast, deltaSouth);
    return horizontalDistanceMeters + (forwardHemisphere ? 0.0 : 10'000.0);
}

inline void evictLeastRecentlyUsedCpuCacheEntries(TerrainTileCpuCacheMap& tileCache) {
    if (tileCache.size() <= terrainTileMaximumCachedCount) {
        return;
    }
    std::vector<std::pair<std::uint64_t, TerrainTileBoundsKey>> agedKeys;
    agedKeys.reserve(tileCache.size());
    for (const auto& [boundsKey, entry] : tileCache) {
        agedKeys.emplace_back(entry.lastUsedFrame, boundsKey);
    }
    const std::size_t removeCount = tileCache.size() - terrainTileMaximumCachedCount;
    std::nth_element(agedKeys.begin(), agedKeys.begin() + static_cast<std::ptrdiff_t>(removeCount), agedKeys.end(),
                     [](const auto& left, const auto& right) noexcept {
                         if (left.first != right.first) {
                             return left.first < right.first;
                         }
                         return left.second < right.second;
                     });
    for (std::size_t index = 0U; index < removeCount; ++index) {
        tileCache.erase(agedKeys[index].second);
    }
}

[[nodiscard]] inline bool hasEmittedStrictAncestor(const TerrainTileBoundsKey& bounds,
                                                   const TerrainTileBoundsSet& emittedBoundsSet) noexcept {
    std::int32_t ancestorEdge = bounds.edgeMeters;
    while (ancestorEdge < cdlodMaximumTileEdgeMeters) {
        ancestorEdge *= 2;
        const TerrainTileBoundsKey ancestorBounds{
            .westMeters = snapCoordinateDown(bounds.westMeters, ancestorEdge),
            .northMeters = snapCoordinateDown(bounds.northMeters, ancestorEdge),
            .edgeMeters = ancestorEdge,
        };
        if (emittedBoundsSet.contains(ancestorBounds)) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] inline std::uint8_t computeDynamicCoarseEdgesMask(const TerrainTileBoundsKey& bounds,
                                                                const TerrainTileBoundsSet& emittedBoundsSet) noexcept {
    struct CardinalNeighborProbe {
        std::int32_t probeEastMeters;
        std::int32_t probeNorthMeters;
        std::uint8_t coarseEdgeBit;
    };

    const std::int32_t west = bounds.westMeters;
    const std::int32_t north = bounds.northMeters;
    const std::int32_t edge = bounds.edgeMeters;
    const std::int32_t halfEdge = edge / 2;
    const std::array<CardinalNeighborProbe, 4U> probes{{
        {west - 1, north + halfEdge, engine::surfaceExplorer::westCoarseEdge},
        {west + edge, north + halfEdge, engine::surfaceExplorer::eastCoarseEdge},
        {west + halfEdge, north - 1, engine::surfaceExplorer::northCoarseEdge},
        {west + halfEdge, north + edge, engine::surfaceExplorer::southCoarseEdge},
    }};
    std::uint8_t effectiveMask = 0U;
    for (const CardinalNeighborProbe& probe : probes) {
        std::int32_t coarseEdge = edge * 2;
        for (int level = 0; level < 3 && coarseEdge <= cdlodMaximumTileEdgeMeters; ++level, coarseEdge *= 2) {
            const TerrainTileBoundsKey neighborCoarseBounds{
                .westMeters = snapCoordinateDown(probe.probeEastMeters, coarseEdge),
                .northMeters = snapCoordinateDown(probe.probeNorthMeters, coarseEdge),
                .edgeMeters = coarseEdge,
            };
            if (emittedBoundsSet.contains(neighborCoarseBounds)) {
                effectiveMask = static_cast<std::uint8_t>(effectiveMask | probe.coarseEdgeBit);
                break;
            }
        }
    }
    return effectiveMask;
}

inline void buildDynamicStitchedFluidBatches(
    std::span<const TerrainTileGpuSlot* const> emittedTiles, archetypeFluid::ArchetypeFluidPassKind passKind,
    const std::array<archetypeFluid::FluidStitchedIndexRange, archetypeFluid::archetypeFluidCoarseEdgeVariantCount>&
        variantRanges,
    TerrainTileBoundsSet& fluidBoundsScratch, std::vector<const TerrainTileGpuSlot*>& matchingSlotsScratch,
    std::vector<archetypeFluid::TileFluidDrawBatch>& batchesOut) {
    batchesOut.clear();
    fluidBoundsScratch.clear();
    matchingSlotsScratch.clear();
    for (const TerrainTileGpuSlot* slot : emittedTiles) {
        if (slot->fluidSlot.resident && slot->fluidSlot.passKind == passKind) {
            fluidBoundsScratch.insert(slot->boundsKey);
            matchingSlotsScratch.push_back(slot);
        }
    }
    if (matchingSlotsScratch.empty()) {
        return;
    }

    batchesOut.reserve(matchingSlotsScratch.size());
    for (const TerrainTileGpuSlot* slot : matchingSlotsScratch) {
        const std::uint8_t effectiveMask = computeDynamicCoarseEdgesMask(slot->boundsKey, fluidBoundsScratch);
        const auto& range = variantRanges[effectiveMask & 0x0FU];
        if (range.indexCount >= 3U) {
            batchesOut.push_back(
                archetypeFluid::TileFluidDrawBatch{slot->fluidSlot.firstVertex, range.firstIndex, range.indexCount});
        }
    }
}

inline void appendResidentTileArchetypeInstancesIfWithinRange(
    const TerrainTileBoundsKey& boundsKey, glm::dvec2 observerChartMeters, double maximumHorizontalDistanceMeters,
    const TerrainTileGpuArenaState& gpuArenas,
    std::vector<const archetypeInstances::CompiledTileArchetypeInstances*>& instanceTilesOut) {
    if (boundsKey.edgeMeters > 2 * cdlodBaseTileEdgeMeters) {
        return;
    }
    const double minimumEast = static_cast<double>(boundsKey.westMeters);
    const double minimumSouth = static_cast<double>(boundsKey.northMeters);
    const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
    const double horizontalDistance = computeHorizontalTileDistanceMeters(
        observerChartMeters, minimumEast, minimumEast + edgeDouble, minimumSouth, minimumSouth + edgeDouble);
    if (horizontalDistance > maximumHorizontalDistanceMeters) {
        return;
    }
    if (const auto iterator = gpuArenas.residentArchetypeInstances.find(boundsKey);
        iterator != gpuArenas.residentArchetypeInstances.end() && iterator->second && !iterator->second->empty()) {
        instanceTilesOut.push_back(iterator->second.get());
    }
}

[[nodiscard]] inline TerrainTileGpuSlot* findAtomicallyResidentSlot(TerrainTileGpuArenaState& gpuArenas,
                                                                    const TerrainTileBoundsKey& boundsKey,
                                                                    std::uint64_t currentFrameNumber) noexcept {
    const auto iterator = gpuArenas.residentTiles.find(boundsKey);
    if (iterator == gpuArenas.residentTiles.end() || !iterator->second.atomicallyResident) {
        return nullptr;
    }
    iterator->second.lastUsedFrame = currentFrameNumber;
    return &iterator->second;
}

[[nodiscard]] inline bool collectResidentDescendantSlotsRecursive(const TerrainTileBoundsKey& parentBounds,
                                                                  int remainingDepth,
                                                                  TerrainTileGpuArenaState& gpuArenas,
                                                                  std::uint64_t currentFrameNumber,
                                                                  std::vector<TerrainTileGpuSlot*>& resolvedSlotsOut) {
    if (remainingDepth <= 0 || parentBounds.edgeMeters < 2 * cdlodBaseTileEdgeMeters) {
        return false;
    }
    const std::int32_t childEdgeMeters = parentBounds.edgeMeters / 2;
    const std::size_t initialCount = resolvedSlotsOut.size();
    for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
        for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
            const TerrainTileBoundsKey childBounds{parentBounds.westMeters + eastQuadrant * childEdgeMeters,
                                                   parentBounds.northMeters + southQuadrant * childEdgeMeters,
                                                   childEdgeMeters};
            if (TerrainTileGpuSlot* residentChild =
                    findAtomicallyResidentSlot(gpuArenas, childBounds, currentFrameNumber)) {
                resolvedSlotsOut.push_back(residentChild);
            } else if (!collectResidentDescendantSlotsRecursive(childBounds, remainingDepth - 1, gpuArenas,
                                                                currentFrameNumber, resolvedSlotsOut)) {
                resolvedSlotsOut.resize(initialCount);
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] inline TerrainTileDrawBatches::CdlodDrawBatch makeCdlodDrawBatch(
    const TerrainTileGpuSlot& slot, const CdlodStitchedIndexRange& range) noexcept {
    const double ringRadiusMeters = computeCdlodSplitRadiusMeters(slot.boundsKey.edgeMeters);
    return TerrainTileDrawBatches::CdlodDrawBatch{
        slot.cdlodSolidSlot.firstVertex,
        range.firstIndex,
        range.indexCount,
        static_cast<float>(ringRadiusMeters * cdlodMorphStartFraction),
        static_cast<float>(ringRadiusMeters * cdlodMorphEndFraction),
        slot.minimumCurvedMeters,
        slot.maximumCurvedMeters,
        slot.hasCurvedBounds,
    };
}

} // namespace derivean::render::terrainTileManager::detail
