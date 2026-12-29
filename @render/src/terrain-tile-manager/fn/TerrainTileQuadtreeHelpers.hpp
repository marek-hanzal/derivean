#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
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

[[nodiscard]] constexpr TerrainTileRepresentationKind alternateRepresentation(
    TerrainTileRepresentationKind representationKind) noexcept {
    return representationKind == TerrainTileRepresentationKind::VolumetricDualContouring
               ? TerrainTileRepresentationKind::SurfaceMeshlet
               : TerrainTileRepresentationKind::VolumetricDualContouring;
}

[[nodiscard]] constexpr std::int32_t snapCoordinateDown(std::int32_t coordinateMeters,
                                                        std::int32_t edgeMeters) noexcept {
    const std::int32_t remainder = coordinateMeters % edgeMeters;
    return remainder < 0 ? (coordinateMeters - remainder - edgeMeters) : (coordinateMeters - remainder);
}

[[nodiscard]] inline double computeHorizontalTileDistanceMeters(glm::dvec2 observerChartMeters, double minimumEastMeters,
                                                                double maximumEastMeters, double minimumSouthMeters,
                                                                double maximumSouthMeters) noexcept {
    const double deltaEastMeters =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouthMeters =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEastMeters, deltaSouthMeters);
}

[[nodiscard]] inline bool isStrictlyOutsideHorizonInnerSquare(double minimumEastMeters, double maximumEastMeters,
                                                              double minimumSouthMeters, double maximumSouthMeters,
                                                              glm::dvec2 horizonRingCenterMeters,
                                                              double horizonRingInnerHalfExtentMeters) noexcept {
    const double relativeMinimumEast = minimumEastMeters - horizonRingCenterMeters.x;
    const double relativeMaximumEast = maximumEastMeters - horizonRingCenterMeters.x;
    const double relativeMinimumSouth = minimumSouthMeters - horizonRingCenterMeters.y;
    const double relativeMaximumSouth = maximumSouthMeters - horizonRingCenterMeters.y;
    return (relativeMaximumEast <= -horizonRingInnerHalfExtentMeters + 0.5) ||
           (relativeMinimumEast >= horizonRingInnerHalfExtentMeters - 0.5) ||
           (relativeMaximumSouth <= -horizonRingInnerHalfExtentMeters + 0.5) ||
           (relativeMinimumSouth >= horizonRingInnerHalfExtentMeters - 0.5);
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
    const bool forwardHemisphere =
        horizontalDistanceMeters <= 48.0 ||
        deltaEast * forwardChartDirection.x + deltaSouth * forwardChartDirection.y >=
            -0.25 * std::hypot(deltaEast, deltaSouth);
    return horizontalDistanceMeters + (forwardHemisphere ? 0.0 : 10'000.0);
}

inline void evictLeastRecentlyUsedCpuCacheEntries(TerrainTileCpuCacheMap& tileCache) {
    if (tileCache.size() <= terrainTileMaximumCachedCount) {
        return;
    }
    std::vector<std::pair<std::uint64_t, TerrainTileKey>> agedKeys;
    agedKeys.reserve(tileCache.size());
    for (const auto& [key, entry] : tileCache) {
        agedKeys.emplace_back(entry.lastUsedFrame, key);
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
    while (ancestorEdge < meshletMaximumTileEdgeMeters) {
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

inline void buildDynamicStitchedFluidBatches(
    std::span<const TerrainTileGpuSlot* const> emittedTiles, archetypeFluid::ArchetypeFluidPassKind passKind,
    const std::array<archetypeFluid::FluidStitchedIndexRange, archetypeFluid::archetypeFluidCoarseEdgeVariantCount>&
        variantRanges,
    std::vector<archetypeFluid::TileFluidDrawBatch>& batchesOut) {
    batchesOut.clear();
    TerrainTileBoundsSet fluidBoundsSet;
    fluidBoundsSet.reserve(emittedTiles.size() * 2U + 16U);
    std::vector<const TerrainTileGpuSlot*> matchingSlots;
    matchingSlots.reserve(emittedTiles.size());
    for (const TerrainTileGpuSlot* slot : emittedTiles) {
        if (slot->fluidSlot.resident && slot->fluidSlot.passKind == passKind) {
            fluidBoundsSet.insert(makeTerrainTileBoundsKey(slot->key));
            matchingSlots.push_back(slot);
        }
    }
    if (matchingSlots.empty()) {
        return;
    }

    struct CardinalNeighborProbe {
        std::int32_t probeEastMeters;
        std::int32_t probeNorthMeters;
        std::uint8_t coarseEdgeBit;
    };
    batchesOut.reserve(matchingSlots.size());
    for (const TerrainTileGpuSlot* slot : matchingSlots) {
        const std::int32_t west = slot->key.westMeters;
        const std::int32_t north = slot->key.northMeters;
        const std::int32_t edge = slot->key.edgeMeters;
        const std::int32_t halfEdge = edge / 2;
        const std::array<CardinalNeighborProbe, 4U> probes{{
            {west - 1, north + halfEdge, engine::surfaceExplorer::westCoarseEdge},
            {west + edge, north + halfEdge, engine::surfaceExplorer::eastCoarseEdge},
            {west + halfEdge, north - 1, engine::surfaceExplorer::northCoarseEdge},
            {west + halfEdge, north + edge, engine::surfaceExplorer::southCoarseEdge},
        }};
        std::uint8_t effectiveCoarseEdgesMask = 0U;
        for (const CardinalNeighborProbe& probe : probes) {
            std::int32_t coarseEdge = edge * 2;
            for (int level = 0; level < 3 && coarseEdge <= meshletMaximumTileEdgeMeters; ++level, coarseEdge *= 2) {
                const TerrainTileBoundsKey neighborCoarseBounds{
                    .westMeters = snapCoordinateDown(probe.probeEastMeters, coarseEdge),
                    .northMeters = snapCoordinateDown(probe.probeNorthMeters, coarseEdge),
                    .edgeMeters = coarseEdge,
                };
                if (fluidBoundsSet.contains(neighborCoarseBounds)) {
                    effectiveCoarseEdgesMask = static_cast<std::uint8_t>(effectiveCoarseEdgesMask | probe.coarseEdgeBit);
                    break;
                }
            }
        }
        const auto& range = variantRanges[effectiveCoarseEdgesMask & 0x0FU];
        if (range.indexCount >= 3U) {
            batchesOut.push_back(
                archetypeFluid::TileFluidDrawBatch{slot->fluidSlot.firstVertex, range.firstIndex, range.indexCount});
        }
    }
}

} // namespace derivean::render::terrainTileManager::detail
