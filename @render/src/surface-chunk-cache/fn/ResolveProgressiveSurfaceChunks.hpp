#pragma once

#include "surface-chunk-cache/fn/BalanceProgressiveCutEdgeFlags.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/SelectProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec4.hpp>
#include <limits>
#include <span>
#include <vector>

namespace derivean::render::world {

// Resolves staticChunks via a 2:1 balanced atomic resident quadtree cut: every unbaked chunk falls back strictly to
// its finest resident ancestor (preventing whole-block collapses when a single leaf is missing), enforces 2:1 balance
// along fallback seams, recomputes post-fallback coarseEdges/fineEdges on the actual emitted cut, and pins every
// rendered chunk plus its cached ancestor chain before LRU eviction runs.
template <typename EmitEntry>
inline void resolveStaticChunksWithProgressiveFallback(
    std::span<const glm::vec4> staticChunks, SurfaceChunkGeometryMap& staticEntries, const EmitEntry& emitEntry,
    std::vector<SurfaceChunkCacheKey>* emittedFallbackAncestorsOut = nullptr, std::uint64_t pinFrameCounter = 0U,
    std::span<const SurfaceChunkCacheKey> activeExternalCutKeys = {}, SurfaceChunkKeySet* combinedCutSetOut = nullptr,
    std::uint32_t* combinedEdgeMaskOut = nullptr) {
    if (emittedFallbackAncestorsOut != nullptr) {
        emittedFallbackAncestorsOut->clear();
    }
    constexpr int maximumAncestorEdgeMeters = engine::surfaceExplorer::outerSurfaceChartExtentMeters;
    SurfaceChunkKeySet blockedAncestors;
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
                pinResidentStaticChunkAncestorChain(key, staticEntries, pinFrameCounter);
                emitEntry(key, iterator->second, chunk);
            }
        }
        return;
    }

    SurfaceChunkKeySet maximalFallbackAncestors;
    extractMaximalDisjointAncestors(blockedAncestors, maximumBlockedEdgeMeters, maximalFallbackAncestors);
    balanceFallbackCutWithResidentAncestors(staticChunks, staticEntries, blockedAncestors, maximumBlockedEdgeMeters,
                                            maximalFallbackAncestors);

    if (emittedFallbackAncestorsOut != nullptr) {
        emittedFallbackAncestorsOut->assign(maximalFallbackAncestors.begin(), maximalFallbackAncestors.end());
    }

    std::vector<SurfaceChunkCacheKey> emittedCutKeys;
    emittedCutKeys.reserve(maximalFallbackAncestors.size() + staticChunks.size());
    SurfaceChunkKeySet emittedCutSet;
    emittedCutSet.reserve(maximalFallbackAncestors.size() + staticChunks.size());
    std::uint32_t emittedEdgeMask = 0U;

    const auto recordEmittedKey = [&](const SurfaceChunkCacheKey& key) {
        if (emittedCutSet.insert(key).second) {
            emittedCutKeys.push_back(key);
            emittedEdgeMask |= static_cast<std::uint32_t>(key.edgeMeters);
        }
    };
    for (const SurfaceChunkCacheKey& ancestorKey : maximalFallbackAncestors) {
        if (staticEntries.contains(ancestorKey)) {
            recordEmittedKey(ancestorKey);
        }
    }
    for (const glm::vec4 chunk : staticChunks) {
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int edgeMeters = static_cast<int>(std::lround(chunk.z));
        if (isChunkCoveredByAncestorSet(westMeters, northMeters, edgeMeters, maximumBlockedEdgeMeters,
                                        maximalFallbackAncestors)) {
            continue;
        }
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        if (staticEntries.contains(key)) {
            recordEmittedKey(key);
        }
    }

    for (const SurfaceChunkCacheKey& externalKey : activeExternalCutKeys) {
        if (!isChunkCoveredByAncestorSet(externalKey.westMeters, externalKey.northMeters, externalKey.edgeMeters,
                                         maximumBlockedEdgeMeters, maximalFallbackAncestors)) {
            emittedCutSet.insert(externalKey);
            emittedEdgeMask |= static_cast<std::uint32_t>(externalKey.edgeMeters);
        }
    }

    for (const SurfaceChunkCacheKey& emittedKey : emittedCutKeys) {
        if (auto iterator = staticEntries.find(emittedKey); iterator != staticEntries.end()) {
            const float resolvedEdgeFlags =
                computePostFallbackEncodedEdgeFlags(emittedKey, emittedCutSet, emittedEdgeMask);
            const glm::vec4 resolvedChunk{static_cast<float>(emittedKey.westMeters),
                                          static_cast<float>(emittedKey.northMeters),
                                          static_cast<float>(emittedKey.edgeMeters), resolvedEdgeFlags};
            pinResidentStaticChunkAncestorChain(emittedKey, staticEntries, pinFrameCounter);
            emitEntry(emittedKey, iterator->second, resolvedChunk);
        }
    }
    if (combinedCutSetOut != nullptr) {
        *combinedCutSetOut = std::move(emittedCutSet);
    }
    if (combinedEdgeMaskOut != nullptr) {
        *combinedEdgeMaskOut = emittedEdgeMask;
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
