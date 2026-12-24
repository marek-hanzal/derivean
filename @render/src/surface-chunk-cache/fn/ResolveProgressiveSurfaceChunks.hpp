#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/SelectProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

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

[[nodiscard]] inline bool hasUnbakedStaticSurfaceChunkKey(std::span<const SurfaceChunkCacheKey> expectedKeys,
                                                          const SurfaceChunkGeometryMap& staticEntries) noexcept {
    return std::ranges::any_of(expectedKeys, [&](const SurfaceChunkCacheKey& key) noexcept {
        return !staticEntries.contains(key);
    });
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
