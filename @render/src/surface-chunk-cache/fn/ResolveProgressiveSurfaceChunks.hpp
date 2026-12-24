#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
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
inline constexpr int coarseCoverMinimumEdgeMeters = 4096;
inline constexpr double maximumChartReanchorShiftMeters = 16'384.0;

[[nodiscard]] inline bool isChartReanchorIdentityTransition(const SurfaceChunkCacheIdentity& previous,
                                                            const SurfaceChunkCacheIdentity& current) noexcept {
    if (previous.hasRelief != current.hasRelief || previous.baseRevision != current.baseRevision ||
        previous.planetSeed != current.planetSeed || previous.sourceRunIdentity != current.sourceRunIdentity ||
        previous.sourceMatterRevision != current.sourceMatterRevision ||
        previous.sourceCrustalSurfaceRevision != current.sourceCrustalSurfaceRevision ||
        previous.radiusMeters != current.radiusMeters) {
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

// Collects the minimal set of missing coarse cover ancestors (>= coarseCoverMinimumEdgeMeters) needed so every
// unbaked static chunk has a ready covering chunk on frame 0 with zero black holes.
inline void collectMissingCoarseCoverChunks(std::span<const glm::vec4> missingChunks,
                                            const SurfaceChunkGeometryMap& staticEntries,
                                            std::vector<glm::vec4>& coarseChunksOut,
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
        const int coverEdge = std::max(edgeMeters, coarseCoverMinimumEdgeMeters);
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

// Prioritizes missing static chunks top-down (coarsest first, then nearest to observer) and caps to budgetCount.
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
                         if (first.z != second.z) {
                             return first.z > second.z;
                         }
                         return squaredChunkDistanceToObserver(first, observerChartMeters) <
                                squaredChunkDistanceToObserver(second, observerChartMeters);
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

// Resolves staticChunks via an atomic quadtree cut: every unbaked chunk falls back to its maximal ready ancestor,
// and siblings inside a fallback ancestor are suppressed so output has zero holes and zero overlapping z-fighting.
template <typename EmitEntry>
inline void resolveStaticChunksWithProgressiveFallback(
    std::span<const glm::vec4> staticChunks, SurfaceChunkGeometryMap& staticEntries, const EmitEntry& emitEntry,
    std::vector<SurfaceChunkCacheKey>* emittedFallbackAncestorsOut = nullptr) {
    if (emittedFallbackAncestorsOut != nullptr) {
        emittedFallbackAncestorsOut->clear();
    }
    constexpr int maximumAncestorEdgeMeters = engine::surfaceExplorer::outerSurfaceChartExtentMeters;
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> blockedAncestors;
    int maximumBlockedEdgeMeters = 0;

    for (const glm::vec4 chunk : staticChunks) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        if (staticEntries.contains(key)) {
            continue;
        }
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int edgeMeters = static_cast<int>(std::lround(chunk.z));
        for (int parentEdge = edgeMeters * 2; parentEdge <= maximumAncestorEdgeMeters; parentEdge *= 2) {
            const SurfaceChunkCacheKey parentKey = makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge);
            if (staticEntries.contains(parentKey)) {
                blockedAncestors.insert(parentKey);
                maximumBlockedEdgeMeters = std::max(maximumBlockedEdgeMeters, parentEdge);
                break;
            }
        }
    }

    if (blockedAncestors.empty()) {
        for (const glm::vec4 chunk : staticChunks) {
            const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
            if (auto iterator = staticEntries.find(key); iterator != staticEntries.end()) {
                emitEntry(key, iterator->second, chunk);
            }
        }
        return;
    }

    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> maximalFallbackAncestors;
    maximalFallbackAncestors.reserve(blockedAncestors.size());
    for (const SurfaceChunkCacheKey& candidate : blockedAncestors) {
        bool coveredByCoarserBlocked = false;
        for (int parentEdge = candidate.edgeMeters * 2; parentEdge <= maximumBlockedEdgeMeters; parentEdge *= 2) {
            if (blockedAncestors.contains(
                    makeCoarseAncestorChunkKey(candidate.westMeters, candidate.northMeters, parentEdge))) {
                coveredByCoarserBlocked = true;
                break;
            }
        }
        if (!coveredByCoarserBlocked) {
            maximalFallbackAncestors.insert(candidate);
        }
    }

    if (emittedFallbackAncestorsOut != nullptr) {
        emittedFallbackAncestorsOut->assign(maximalFallbackAncestors.begin(), maximalFallbackAncestors.end());
    }
    for (const SurfaceChunkCacheKey& ancestorKey : maximalFallbackAncestors) {
        if (auto iterator = staticEntries.find(ancestorKey); iterator != staticEntries.end()) {
            const glm::vec4 ancestorChunk{static_cast<float>(ancestorKey.westMeters),
                                          static_cast<float>(ancestorKey.northMeters),
                                          static_cast<float>(ancestorKey.edgeMeters), 0.0f};
            emitEntry(ancestorKey, iterator->second, ancestorChunk);
        }
    }

    for (const glm::vec4 chunk : staticChunks) {
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int edgeMeters = static_cast<int>(std::lround(chunk.z));
        bool suppressedByFallbackAncestor = false;
        for (int parentEdge = edgeMeters; parentEdge <= maximumBlockedEdgeMeters; parentEdge *= 2) {
            if (maximalFallbackAncestors.contains(makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge))) {
                suppressedByFallbackAncestor = true;
                break;
            }
        }
        if (suppressedByFallbackAncestor) {
            continue;
        }
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        if (auto iterator = staticEntries.find(key); iterator != staticEntries.end()) {
            emitEntry(key, iterator->second, chunk);
        }
    }
}

[[nodiscard]] inline bool surfaceChunkCoveredByFallbackAncestors(
    glm::vec4 chunk, std::span<const SurfaceChunkCacheKey> fallbackAncestors) noexcept {
    if (fallbackAncestors.empty()) {
        return false;
    }
    const int westMeters = static_cast<int>(std::lround(chunk.x));
    const int northMeters = static_cast<int>(std::lround(chunk.y));
    const int edgeMeters = static_cast<int>(std::lround(chunk.z));
    for (const SurfaceChunkCacheKey& ancestor : fallbackAncestors) {
        if (ancestor.edgeMeters >= edgeMeters && westMeters >= ancestor.westMeters &&
            westMeters + edgeMeters <= ancestor.westMeters + ancestor.edgeMeters &&
            northMeters >= ancestor.northMeters &&
            northMeters + edgeMeters <= ancestor.northMeters + ancestor.edgeMeters) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::render::world
