#pragma once

#include "surface-chunk-cache/fn/SelectProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world {

// Pins every resident ancestor of emittedKey along the quadtree chain so LRU eviction never deletes warm fallback
// parents. Walks the full chain so freshly baked stepping-stone intermediates never block pinning coarser ancestors.
inline void pinResidentStaticChunkAncestorChain(const SurfaceChunkCacheKey& emittedKey,
                                                SurfaceChunkGeometryMap& staticEntries,
                                                std::uint64_t frameCounter) noexcept {
    if (frameCounter == 0U || emittedKey.edgeMeters <= 0) {
        return;
    }
    for (int parentEdge = emittedKey.edgeMeters * 2; parentEdge <= maximumCoarseCoverEdgeMeters; parentEdge *= 2) {
        const SurfaceChunkCacheKey parentKey =
            makeCoarseAncestorChunkKey(emittedKey.westMeters, emittedKey.northMeters, parentEdge);
        if (auto iterator = staticEntries.find(parentKey); iterator != staticEntries.end()) {
            iterator->second.lastUsedFrame = frameCounter;
        }
    }
}

// Re-derives maximal disjoint fallback ancestors from blockedAncestors (suppressing any nested fallback).
inline void extractMaximalDisjointAncestors(const SurfaceChunkKeySet& blockedAncestors, int maximumBlockedEdgeMeters,
                                            SurfaceChunkKeySet& maximalAncestorsOut) {
    maximalAncestorsOut.clear();
    maximalAncestorsOut.reserve(blockedAncestors.size());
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
            maximalAncestorsOut.insert(candidate);
        }
    }
}

[[nodiscard]] inline bool isChunkCoveredByAncestorSet(int westMeters, int northMeters, int edgeMeters,
                                                      int maximumAncestorEdgeMeters,
                                                      const SurfaceChunkKeySet& ancestors) noexcept {
    for (int parentEdge = edgeMeters; parentEdge <= maximumAncestorEdgeMeters; parentEdge *= 2) {
        if (ancestors.contains(makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge))) {
            return true;
        }
    }
    return false;
}

// Enforces 2:1 balance between emitted fallback ancestors and both surviving finer chunks and finer fallback ancestors
// whenever a resident intermediate ancestor is available, preventing 4:1..32:1 unstitched jumps along fallback borders.
inline void balanceFallbackCutWithResidentAncestors(std::span<const glm::vec4> staticChunks,
                                                    const SurfaceChunkGeometryMap& staticEntries,
                                                    SurfaceChunkKeySet& blockedAncestorsInOut,
                                                    int& maximumBlockedEdgeMetersInOut,
                                                    SurfaceChunkKeySet& maximalAncestorsInOut) {
    constexpr int extentMeters = engine::surfaceExplorer::outerSurfaceChartExtentMeters;
    for (int passIndex = 0; passIndex < 16; ++passIndex) {
        std::uint32_t maximalEdgeMask = 0U;
        for (const SurfaceChunkCacheKey& ancestor : maximalAncestorsInOut) {
            maximalEdgeMask |= static_cast<std::uint32_t>(ancestor.edgeMeters);
        }
        bool promotedAnyNeighbor = false;
        const auto promoteCandidateIfUnbalanced = [&](int westMeters, int northMeters, int edgeMeters) {
            if (maximumBlockedEdgeMetersInOut < edgeMeters * 4) {
                return;
            }
            const int halfEdgeMeters = edgeMeters / 2;
            const std::array<std::pair<int, int>, 4U> neighborProbes{{
                {westMeters - 1, northMeters + halfEdgeMeters},
                {westMeters + edgeMeters, northMeters + halfEdgeMeters},
                {westMeters + halfEdgeMeters, northMeters - 1},
                {westMeters + halfEdgeMeters, northMeters + edgeMeters},
            }};
            int coarsestAdjacentFallbackEdge = 0;
            for (const auto& [probeEastMeters, probeNorthMeters] : neighborProbes) {
                if (probeEastMeters < -extentMeters || probeEastMeters >= extentMeters ||
                    probeNorthMeters < -extentMeters || probeNorthMeters >= extentMeters) {
                    continue;
                }
                for (int candidateEdge = edgeMeters * 4; candidateEdge <= maximumBlockedEdgeMetersInOut;
                     candidateEdge *= 2) {
                    if ((maximalEdgeMask & static_cast<std::uint32_t>(candidateEdge)) == 0U) {
                        continue;
                    }
                    if (maximalAncestorsInOut.contains(
                            makeCoarseAncestorChunkKey(probeEastMeters, probeNorthMeters, candidateEdge))) {
                        coarsestAdjacentFallbackEdge = std::max(coarsestAdjacentFallbackEdge, candidateEdge);
                        break;
                    }
                }
            }
            if (coarsestAdjacentFallbackEdge < edgeMeters * 4) {
                return;
            }
            const int minimumBalancedEdgeMeters = coarsestAdjacentFallbackEdge / 2;
            for (int parentEdge = minimumBalancedEdgeMeters; parentEdge <= extentMeters; parentEdge *= 2) {
                const SurfaceChunkCacheKey parentKey = makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge);
                if (staticEntries.contains(parentKey)) {
                    if (blockedAncestorsInOut.insert(parentKey).second) {
                        maximumBlockedEdgeMetersInOut = std::max(maximumBlockedEdgeMetersInOut, parentEdge);
                        promotedAnyNeighbor = true;
                    }
                    break;
                }
            }
        };
        for (const glm::vec4 chunk : staticChunks) {
            const int edgeMeters = static_cast<int>(std::lround(chunk.z));
            if (maximumBlockedEdgeMetersInOut < edgeMeters * 4) {
                continue;
            }
            const int westMeters = static_cast<int>(std::lround(chunk.x));
            const int northMeters = static_cast<int>(std::lround(chunk.y));
            if (isChunkCoveredByAncestorSet(westMeters, northMeters, edgeMeters, maximumBlockedEdgeMetersInOut,
                                            maximalAncestorsInOut)) {
                continue;
            }
            promoteCandidateIfUnbalanced(westMeters, northMeters, edgeMeters);
        }
        for (const SurfaceChunkCacheKey& ancestor : maximalAncestorsInOut) {
            promoteCandidateIfUnbalanced(ancestor.westMeters, ancestor.northMeters, ancestor.edgeMeters);
        }
        if (!promotedAnyNeighbor) {
            break;
        }
        extractMaximalDisjointAncestors(blockedAncestorsInOut, maximumBlockedEdgeMetersInOut, maximalAncestorsInOut);
    }
}

// Recomputes exact 2:1 coarseEdges and fineEdges strictly on the actual resident rendered cut (post-fallback) so
// fallback tiles never sit unstitched (chunk.w = 0) next to finer tiles.
[[nodiscard]] inline float computePostFallbackEncodedEdgeFlags(const SurfaceChunkCacheKey& key,
                                                               const SurfaceChunkKeySet& emittedCutSet,
                                                               std::uint32_t emittedEdgeMask) noexcept {
    using namespace engine::surfaceExplorer;
    constexpr int extentMeters = outerSurfaceChartExtentMeters;
    const int westMeters = key.westMeters;
    const int northMeters = key.northMeters;
    const int edgeMeters = key.edgeMeters;
    const int halfEdgeMeters = edgeMeters / 2;
    const int coarseEdgeMeters = edgeMeters * 2;
    const bool anyCoarserLevelPresent = (emittedEdgeMask & static_cast<std::uint32_t>(coarseEdgeMeters)) != 0U;
    const bool anyFinerLevelPresent = halfEdgeMeters >= smallestSurfaceChunkMeters &&
                                      (emittedEdgeMask & static_cast<std::uint32_t>(halfEdgeMeters)) != 0U;

    const auto hasCoarserEmittedNeighbor = [&](int probeEastMeters, int probeNorthMeters) noexcept {
        if (!anyCoarserLevelPresent || probeEastMeters < -extentMeters || probeEastMeters >= extentMeters ||
            probeNorthMeters < -extentMeters || probeNorthMeters >= extentMeters) {
            return false;
        }
        return emittedCutSet.contains(makeCoarseAncestorChunkKey(probeEastMeters, probeNorthMeters, coarseEdgeMeters));
    };
    const auto hasFinerEmittedNeighbor = [&](int probeEastMeters, int probeNorthMeters, int alternateEastMeters,
                                             int alternateNorthMeters) noexcept {
        if (!anyFinerLevelPresent || probeEastMeters < -extentMeters || probeEastMeters >= extentMeters ||
            probeNorthMeters < -extentMeters || probeNorthMeters >= extentMeters) {
            return false;
        }
        return emittedCutSet.contains(makeCoarseAncestorChunkKey(probeEastMeters, probeNorthMeters, halfEdgeMeters)) ||
               emittedCutSet.contains(
                   makeCoarseAncestorChunkKey(alternateEastMeters, alternateNorthMeters, halfEdgeMeters));
    };

    const unsigned coarseEdges =
        (hasCoarserEmittedNeighbor(westMeters - 1, northMeters + halfEdgeMeters) ? westCoarseEdge : 0U) |
        (hasCoarserEmittedNeighbor(westMeters + edgeMeters, northMeters + halfEdgeMeters) ? eastCoarseEdge : 0U) |
        (hasCoarserEmittedNeighbor(westMeters + halfEdgeMeters, northMeters - 1) ? northCoarseEdge : 0U) |
        (hasCoarserEmittedNeighbor(westMeters + halfEdgeMeters, northMeters + edgeMeters) ? southCoarseEdge : 0U);
    const unsigned finerEdges =
        (hasFinerEmittedNeighbor(westMeters - 1, northMeters, westMeters - 1, northMeters + halfEdgeMeters)
             ? westCoarseEdge
             : 0U) |
        (hasFinerEmittedNeighbor(westMeters + edgeMeters, northMeters, westMeters + edgeMeters,
                                 northMeters + halfEdgeMeters)
             ? eastCoarseEdge
             : 0U) |
        (hasFinerEmittedNeighbor(westMeters, northMeters - 1, westMeters + halfEdgeMeters, northMeters - 1)
             ? northCoarseEdge
             : 0U) |
        (hasFinerEmittedNeighbor(westMeters, northMeters + edgeMeters, westMeters + halfEdgeMeters,
                                 northMeters + edgeMeters)
             ? southCoarseEdge
             : 0U);
    const unsigned resolvedFinerEdges = finerEdges & ~coarseEdges;
    return static_cast<float>(coarseEdges | (resolvedFinerEdges << 4U));
}

} // namespace derivean::render::world
