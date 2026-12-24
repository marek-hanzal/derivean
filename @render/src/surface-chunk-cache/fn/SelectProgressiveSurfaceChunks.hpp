#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

inline constexpr std::size_t staticProgressiveChunkBudgetPerFrame = 96U;
inline constexpr std::size_t dynamicBaseProgressiveBudgetPerFrame = 64U;
inline constexpr double staticProgressiveWallBudgetMilliseconds = 5.0;
inline constexpr int maximumCoarseCoverEdgeMeters = 524'288;
inline constexpr int coarseCoverMinimumEdgeMeters = 4096;
inline constexpr int nearCoarseCoverMinimumEdgeMeters = 128;
inline constexpr double nearCoarseCoverRadiusMeters = 512.0;
inline constexpr float immediateForegroundMaximumEdgeMeters = 16.0f;
inline constexpr double immediateForegroundRadiusMeters = 64.0;
inline constexpr double maximumChartReanchorShiftMeters = 16'384.0;

[[nodiscard]] inline bool isChartReanchorIdentityTransition(const SurfaceChunkCacheIdentity& previous,
                                                            const SurfaceChunkCacheIdentity& current) noexcept {
    if (previous.hasRelief != current.hasRelief || previous.baseRevision != current.baseRevision ||
        previous.planetSeed != current.planetSeed || previous.sourceRunIdentity != current.sourceRunIdentity ||
        previous.sourceMatterRevision != current.sourceMatterRevision ||
        previous.sourceCrustalSurfaceRevision != current.sourceCrustalSurfaceRevision ||
        previous.landingGeneration != current.landingGeneration || previous.radiusMeters != current.radiusMeters) {
        return false;
    }
    const double normalDot = std::clamp(glm::dot(previous.explorerUp, current.explorerUp), -1.0, 1.0);
    const double shiftMeters = std::acos(normalDot) * std::max(current.radiusMeters, 1.0);
    return shiftMeters <= maximumChartReanchorShiftMeters;
}

[[nodiscard]] inline int snapChunkCoordinateDown(int coordinateMeters, int edgeMeters) noexcept {
    const int remainder = coordinateMeters % edgeMeters;
    return coordinateMeters - remainder - (remainder < 0 ? edgeMeters : 0);
}

[[nodiscard]] inline SurfaceChunkCacheKey makeCoarseAncestorChunkKey(int westMeters, int northMeters,
                                                                     int ancestorEdgeMeters) noexcept {
    return SurfaceChunkCacheKey{
        .westMeters = snapChunkCoordinateDown(westMeters, ancestorEdgeMeters),
        .northMeters = snapChunkCoordinateDown(northMeters, ancestorEdgeMeters),
        .edgeMeters = ancestorEdgeMeters,
        .encodedEdgeFlags = 0U,
    };
}

[[nodiscard]] inline double squaredChunkDistanceToObserver(glm::vec4 chunk, glm::dvec2 observerChartMeters) noexcept {
    const double halfEdge = 0.5 * static_cast<double>(chunk.z);
    const double deltaEast = static_cast<double>(chunk.x) + halfEdge - observerChartMeters.x;
    const double deltaSouth = static_cast<double>(chunk.y) + halfEdge - observerChartMeters.y;
    return deltaEast * deltaEast + deltaSouth * deltaSouth;
}

[[nodiscard]] inline double squaredDistanceFromPointToChunkBox(SurfaceChunkCacheKey chunkBox,
                                                               glm::dvec2 pointMeters) noexcept {
    const double minimumEastMeters = static_cast<double>(chunkBox.westMeters);
    const double maximumEastMeters = static_cast<double>(chunkBox.westMeters + chunkBox.edgeMeters);
    const double minimumNorthMeters = static_cast<double>(chunkBox.northMeters);
    const double maximumNorthMeters = static_cast<double>(chunkBox.northMeters + chunkBox.edgeMeters);
    const double deltaEastMeters =
        std::max({minimumEastMeters - pointMeters.x, 0.0, pointMeters.x - maximumEastMeters});
    const double deltaNorthMeters =
        std::max({minimumNorthMeters - pointMeters.y, 0.0, pointMeters.y - maximumNorthMeters});
    return deltaEastMeters * deltaEastMeters + deltaNorthMeters * deltaNorthMeters;
}

// Evaluates a strictly disjoint graded quadtree cover size around the observer: <= 128 m inside 512 m, graded
// 256..2048 m around the 512 m ring, and distance-proportional 4096..524288 m cover out to the horizon so total cover
// stays tiny (< 96 chunks) and coarser ancestors never overlap or suppress near cover.
[[nodiscard]] inline int resolveGradedCoarseCoverEdgeMeters(int westMeters, int northMeters, int edgeMeters,
                                                            glm::dvec2 observerChartMeters) noexcept {
    const int minimumCoverEdgeMeters = std::max(edgeMeters, nearCoarseCoverMinimumEdgeMeters);
    int coverEdgeMeters = std::max(edgeMeters, maximumCoarseCoverEdgeMeters);
    constexpr double nearRadiusSquaredMeters = nearCoarseCoverRadiusMeters * nearCoarseCoverRadiusMeters;
    while (coverEdgeMeters > minimumCoverEdgeMeters) {
        const SurfaceChunkCacheKey ancestorBox = makeCoarseAncestorChunkKey(westMeters, northMeters, coverEdgeMeters);
        const double boxDistanceSquaredMeters = squaredDistanceFromPointToChunkBox(ancestorBox, observerChartMeters);
        const double farSubdivideRadiusMeters = 0.5 * static_cast<double>(coverEdgeMeters);
        const bool subdivideFarRegion = coverEdgeMeters > coarseCoverMinimumEdgeMeters &&
                                        boxDistanceSquaredMeters < farSubdivideRadiusMeters * farSubdivideRadiusMeters;
        const bool subdivideNearRegion = boxDistanceSquaredMeters < nearRadiusSquaredMeters;
        if (subdivideFarRegion || subdivideNearRegion) {
            coverEdgeMeters /= 2;
        } else {
            break;
        }
    }
    return coverEdgeMeters;
}

// Collects the minimal set of missing graded coarse cover ancestors needed so every unbaked static chunk has a ready
// covering chunk on frame 0 with zero black holes and crisp <= 128 m near-observer cover.
inline void collectMissingCoarseCoverChunks(std::span<const glm::vec4> missingChunks,
                                            const SurfaceChunkGeometryMap& staticEntries,
                                            glm::dvec2 observerChartMeters, std::vector<glm::vec4>& coarseChunksOut,
                                            std::vector<SurfaceChunkCacheKey>& coarseKeysOut) {
    coarseChunksOut.clear();
    coarseKeysOut.clear();
    constexpr int maximumAncestorEdgeMeters = engine::surfaceExplorer::outerSurfaceChartExtentMeters;
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> seenCoverKeys;
    for (const glm::vec4 chunk : missingChunks) {
        if (staticEntries.contains(makeSurfaceChunkCacheKey(chunk))) {
            continue;
        }
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int edgeMeters = static_cast<int>(std::lround(chunk.z));
        bool coveredByReadyAncestor = false;
        for (int parentEdge = edgeMeters * 2; parentEdge <= maximumAncestorEdgeMeters; parentEdge *= 2) {
            const SurfaceChunkCacheKey parentKey = makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge);
            if (staticEntries.contains(parentKey)) {
                coveredByReadyAncestor = true;
                break;
            }
        }
        if (coveredByReadyAncestor) {
            continue;
        }
        const int coverEdge =
            resolveGradedCoarseCoverEdgeMeters(westMeters, northMeters, edgeMeters, observerChartMeters);
        const SurfaceChunkCacheKey coverKey = makeCoarseAncestorChunkKey(westMeters, northMeters, coverEdge);
        if (staticEntries.contains(coverKey) || !seenCoverKeys.insert(coverKey).second) {
            continue;
        }
        const float edgeFlags = (coverEdge == edgeMeters) ? chunk.w : 0.0f;
        coarseChunksOut.emplace_back(static_cast<float>(coverKey.westMeters), static_cast<float>(coverKey.northMeters),
                                     static_cast<float>(coverKey.edgeMeters), edgeFlags);
        coarseKeysOut.push_back(coverKey);
    }
}

[[nodiscard]] inline bool isImmediateForegroundSurfaceChunk(glm::vec4 chunk, double squaredDistanceMeters) noexcept {
    constexpr double immediateRadiusSquaredMeters = immediateForegroundRadiusMeters * immediateForegroundRadiusMeters;
    return chunk.z <= immediateForegroundMaximumEdgeMeters && squaredDistanceMeters <= immediateRadiusSquaredMeters;
}

// Prioritizes immediate foreground chunks (edge <= 16 m within 64 m, nearest first), then remaining chunks top-down
// (coarsest first, then nearest to observer) and caps to budgetCount.
inline void selectBudgetedMissingStaticChunks(std::vector<glm::vec4>& missingChunksInOut,
                                              std::vector<SurfaceChunkCacheKey>& missingKeysInOut,
                                              glm::dvec2 observerChartMeters, std::size_t budgetCount) {
    if (missingChunksInOut.size() <= budgetCount) {
        return;
    }
    std::vector<std::size_t> order(missingChunksInOut.size());
    for (std::size_t index = 0U; index < order.size(); ++index) {
        order[index] = index;
    }
    std::nth_element(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(budgetCount), order.end(),
                     [&](std::size_t firstIndex, std::size_t secondIndex) noexcept {
                         const glm::vec4 first = missingChunksInOut[firstIndex];
                         const glm::vec4 second = missingChunksInOut[secondIndex];
                         const double firstDistanceSquared = squaredChunkDistanceToObserver(first, observerChartMeters);
                         const double secondDistanceSquared =
                             squaredChunkDistanceToObserver(second, observerChartMeters);
                         const bool firstForeground = isImmediateForegroundSurfaceChunk(first, firstDistanceSquared);
                         const bool secondForeground = isImmediateForegroundSurfaceChunk(second, secondDistanceSquared);
                         if (firstForeground != secondForeground) {
                             return firstForeground;
                         }
                         if (firstForeground) {
                             if (firstDistanceSquared != secondDistanceSquared) {
                                 return firstDistanceSquared < secondDistanceSquared;
                             }
                             return first.z < second.z;
                         }
                         if (first.z != second.z) {
                             return first.z > second.z;
                         }
                         return firstDistanceSquared < secondDistanceSquared;
                     });
    std::vector<glm::vec4> selectedChunks;
    std::vector<SurfaceChunkCacheKey> selectedKeys;
    selectedChunks.reserve(budgetCount);
    selectedKeys.reserve(budgetCount);
    for (std::size_t slot = 0U; slot < budgetCount; ++slot) {
        selectedChunks.push_back(missingChunksInOut[order[slot]]);
        selectedKeys.push_back(missingKeysInOut[order[slot]]);
    }
    missingChunksInOut = std::move(selectedChunks);
    missingKeysInOut = std::move(selectedKeys);
}

} // namespace derivean::render::world
