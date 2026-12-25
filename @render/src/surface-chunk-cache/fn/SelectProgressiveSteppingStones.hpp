#pragma once

#include "surface-chunk-cache/fn/SelectProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

// Collects missing intermediate quadtree parents (parent-before-child, nearest-to-observer first) between coarse cover
// ancestors and missing leaf chunks so top-down fallback splits smoothly quadrant by quadrant (128 -> 64 -> 32 -> 16 ->
// 8 -> 4 m) instead of holding an entire coarse block while waiting for every leaf.
inline void collectMissingIntermediateSteppingStones(std::span<const glm::vec4> missingChunks,
                                                     const SurfaceChunkGeometryMap& staticEntries,
                                                     const SurfaceChunkKeySet& alreadyQueuedKeys,
                                                     glm::dvec2 observerChartMeters, std::size_t budgetCount,
                                                     std::vector<glm::vec4>& steppingChunksOut,
                                                     std::vector<SurfaceChunkCacheKey>& steppingKeysOut) {
    steppingChunksOut.clear();
    steppingKeysOut.clear();
    if (budgetCount == 0U || missingChunks.empty()) {
        return;
    }
    constexpr int maximumAncestorEdgeMeters = engine::surfaceExplorer::outerSurfaceChartExtentMeters;
    SurfaceChunkKeySet seenKeys;
    std::vector<SurfaceChunkCacheKey> candidateKeys;
    for (const glm::vec4 chunk : missingChunks) {
        const SurfaceChunkCacheKey leafKey = makeSurfaceChunkCacheKey(chunk);
        if (staticEntries.contains(leafKey)) {
            continue;
        }
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int leafEdgeMeters = static_cast<int>(std::lround(chunk.z));
        int residentAncestorEdgeMeters = 0;
        for (int parentEdge = leafEdgeMeters * 2; parentEdge <= maximumAncestorEdgeMeters; parentEdge *= 2) {
            const SurfaceChunkCacheKey parentKey = makeCoarseAncestorChunkKey(westMeters, northMeters, parentEdge);
            if (staticEntries.contains(parentKey)) {
                residentAncestorEdgeMeters = parentEdge;
                break;
            }
        }
        if (residentAncestorEdgeMeters <= leafEdgeMeters * 2) {
            continue;
        }
        // Only insert the immediate missing child level below the resident ancestor for near/mid terrain (<= 256 m) so
        // refinement advances strictly parent-before-child without wasting budget on throwaway far-horizon
        // intermediates.
        const int steppingEdgeMeters = residentAncestorEdgeMeters / 2;
        if (steppingEdgeMeters > 256) {
            continue;
        }
        const SurfaceChunkCacheKey steppingKey =
            makeCoarseAncestorChunkKey(westMeters, northMeters, steppingEdgeMeters);
        if (staticEntries.contains(steppingKey) || alreadyQueuedKeys.contains(steppingKey) ||
            !seenKeys.insert(steppingKey).second) {
            continue;
        }
        candidateKeys.push_back(steppingKey);
    }
    if (candidateKeys.empty()) {
        return;
    }
    const auto comparator = [&](const SurfaceChunkCacheKey& first, const SurfaceChunkCacheKey& second) noexcept {
        const double firstDistanceSquared = squaredDistanceFromPointToChunkBox(first, observerChartMeters);
        const double secondDistanceSquared = squaredDistanceFromPointToChunkBox(second, observerChartMeters);
        if (firstDistanceSquared != secondDistanceSquared) {
            return firstDistanceSquared < secondDistanceSquared;
        }
        return first.edgeMeters > second.edgeMeters;
    };
    if (candidateKeys.size() > budgetCount) {
        std::nth_element(candidateKeys.begin(), candidateKeys.begin() + static_cast<std::ptrdiff_t>(budgetCount),
                         candidateKeys.end(), comparator);
        candidateKeys.resize(budgetCount);
    }
    steppingChunksOut.reserve(candidateKeys.size());
    steppingKeysOut.reserve(candidateKeys.size());
    for (const SurfaceChunkCacheKey& key : candidateKeys) {
        steppingChunksOut.emplace_back(static_cast<float>(key.westMeters), static_cast<float>(key.northMeters),
                                       static_cast<float>(key.edgeMeters), 0.0f);
        steppingKeysOut.push_back(key);
    }
}

template <typename BakeBatch>
inline void bakeMissingStaticChunksProgressively(std::span<const glm::vec4> missingChunks,
                                                 std::span<const SurfaceChunkCacheKey> missingKeys,
                                                 const SurfaceChunkGeometryMap& staticEntries,
                                                 const SurfaceChunkKeySet& deferredDynamicKeys,
                                                 glm::dvec2 observerChartMeters, const BakeBatch& bakeAndCommitBatch,
                                                 std::span<const SurfaceChunkCacheKey> activeDynamicKeys = {}) {
    std::vector<glm::vec4> combinedBatchChunks;
    std::vector<SurfaceChunkCacheKey> combinedBatchKeys;
    collectMissingCoarseCoverChunks(missingChunks, staticEntries, observerChartMeters, combinedBatchChunks,
                                    combinedBatchKeys, &deferredDynamicKeys, activeDynamicKeys);
    if (combinedBatchChunks.size() >= staticProgressiveChunkBudgetPerFrame) {
        bakeAndCommitBatch(combinedBatchChunks, combinedBatchKeys);
        return;
    }
    SurfaceChunkKeySet bakedBatchKeys;
    bakedBatchKeys.reserve(staticProgressiveChunkBudgetPerFrame);
    for (const SurfaceChunkCacheKey& coarseKey : combinedBatchKeys) {
        bakedBatchKeys.insert(coarseKey);
    }

    // Combine coarse cover, parent-before-child stepping stones, and nearest missing chunks into ONE parallel workQueue
    // dispatch so continuous flight avoids redundant thread-pool barriers and commit passes.
    const std::size_t remainingBudget = staticProgressiveChunkBudgetPerFrame - combinedBatchChunks.size();
    std::vector<glm::vec4> steppingChunks;
    std::vector<SurfaceChunkCacheKey> steppingKeys;
    collectMissingIntermediateSteppingStones(missingChunks, staticEntries, bakedBatchKeys, observerChartMeters,
                                             remainingBudget, steppingChunks, steppingKeys);
    combinedBatchChunks.insert(combinedBatchChunks.end(), steppingChunks.begin(), steppingChunks.end());
    combinedBatchKeys.insert(combinedBatchKeys.end(), steppingKeys.begin(), steppingKeys.end());
    for (const SurfaceChunkCacheKey& steppingKey : steppingKeys) {
        bakedBatchKeys.insert(steppingKey);
    }
    if (combinedBatchChunks.size() < staticProgressiveChunkBudgetPerFrame) {
        // Never skip deferredDynamicKeys: baking ready 4 m/8 m static translucent-water chunks keeps deferred dynamic
        // tiles on Pass 2 without triggering a 128 m Pass-1 fallback over active dynamic water.
        std::vector<glm::vec4> remainingChunks;
        std::vector<SurfaceChunkCacheKey> remainingKeys;
        remainingChunks.reserve(missingChunks.size());
        remainingKeys.reserve(missingKeys.size());
        for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
            if (!bakedBatchKeys.contains(missingKeys[index])) {
                remainingChunks.push_back(missingChunks[index]);
                remainingKeys.push_back(missingKeys[index]);
            }
        }
        selectBudgetedMissingStaticChunks(remainingChunks, remainingKeys, observerChartMeters,
                                          staticProgressiveChunkBudgetPerFrame - combinedBatchChunks.size());
        combinedBatchChunks.insert(combinedBatchChunks.end(), remainingChunks.begin(), remainingChunks.end());
        combinedBatchKeys.insert(combinedBatchKeys.end(), remainingKeys.begin(), remainingKeys.end());
    }
    bakeAndCommitBatch(combinedBatchChunks, combinedBatchKeys);
}

} // namespace derivean::render::world
