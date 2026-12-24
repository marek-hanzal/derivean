#include "surface-chunk-cache/fn/AdvanceSurfaceChunkMorphTransitions.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"

#include <algorithm>
#include <utility>

namespace derivean::render::world {
namespace {

void reanchorAdjacentActiveTransitions(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& totalStaticEstimatedBytes, std::size_t& lastFrameTransitionUpdatedCount,
    double currentDisplayTimeSeconds, std::span<const glm::vec4> missingChunks,
    std::span<const SurfaceChunkCacheKey> missingKeys, std::span<const std::size_t> morphQueue) {
    if (morphQueue.empty() || activeTransitionKeys.empty()) {
        return;
    }
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> rebuiltKeySet(missingKeys.begin(),
                                                                                     missingKeys.end());
    std::vector<SurfaceChunkCacheKey> remainingActiveKeys;
    remainingActiveKeys.reserve(activeTransitionKeys.size());
    for (const SurfaceChunkCacheKey& activeKey : activeTransitionKeys) {
        if (!rebuiltKeySet.contains(activeKey)) {
            remainingActiveKeys.push_back(activeKey);
        }
    }
    std::vector<glm::vec4> frontierChunks;
    frontierChunks.reserve(morphQueue.size() + remainingActiveKeys.size());
    for (const std::size_t morphedIndex : morphQueue) {
        frontierChunks.push_back(missingChunks[morphedIndex]);
    }
    for (std::size_t frontierHead = 0U; frontierHead < frontierChunks.size(); ++frontierHead) {
        const glm::vec4 frontierChunk = frontierChunks[frontierHead];
        for (std::size_t slot = 0U; slot < remainingActiveKeys.size();) {
            const SurfaceChunkCacheKey candidateKey = remainingActiveKeys[slot];
            auto candidateIterator = staticEntries.find(candidateKey);
            if (candidateIterator == staticEntries.end() || !candidateIterator->second.transitionActive ||
                candidateIterator->second.roofKind != SurfaceChunkRoofKind::Heightfield ||
                candidateIterator->second.heightfieldRoofWords.size() < heightfieldSurfaceChunkDrawWords) {
                activeTransitionKeys.erase(candidateKey);
                remainingActiveKeys[slot] = remainingActiveKeys.back();
                remainingActiveKeys.pop_back();
                continue;
            }
            const glm::vec4 candidateChunk = candidateIterator->second.heightfieldRoofWords[0U];
            if (!surfaceChunkRectanglesTouchOrOverlap(frontierChunk, candidateChunk)) {
                ++slot;
                continue;
            }
            advanceStaticChunkTransitionAndAccounting(candidateKey, candidateIterator->second, true,
                                                      currentDisplayTimeSeconds, totalStaticEstimatedBytes,
                                                      activeTransitionKeys, lastFrameTransitionUpdatedCount);
            if (candidateIterator->second.transitionActive) {
                candidateIterator->second.transitionSourceHeightfieldWords =
                    candidateIterator->second.heightfieldRoofWords;
                candidateIterator->second.transitionStartTimeSeconds = currentDisplayTimeSeconds;
                candidateIterator->second.transitionDurationSeconds = heightfieldTemporalTransitionDurationSeconds;
                candidateIterator->second.lastTransitionDisplayTimeSeconds = currentDisplayTimeSeconds;
                frontierChunks.push_back(candidateChunk);
            }
            remainingActiveKeys[slot] = remainingActiveKeys.back();
            remainingActiveKeys.pop_back();
        }
    }
}

} // namespace

void advanceStaticChunkTransitionAndAccounting(
    const SurfaceChunkCacheKey& key, CachedSurfaceChunkGeometry& entry, bool displayTimeEnabled,
    double currentDisplayTimeSeconds, std::size_t& totalStaticEstimatedBytes,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& lastFrameTransitionUpdatedCount) {
    if (!entry.transitionActive) {
        return;
    }
    const std::size_t previousBytes = entry.estimatedBytes;
    bool updated = false;
    if (displayTimeEnabled) {
        updated = advanceHeightfieldChunkTransition(entry, currentDisplayTimeSeconds);
    } else {
        finishHeightfieldChunkTransitionToTarget(entry, currentDisplayTimeSeconds);
        updated = true;
    }
    if (updated) {
        entry.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
        ++lastFrameTransitionUpdatedCount;
    }
    if (!entry.transitionActive) {
        totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, previousBytes);
        updateSurfaceChunkEstimatedBytesWithTransition(entry);
        totalStaticEstimatedBytes += entry.estimatedBytes;
        activeTransitionKeys.erase(key);
    }
}

void commitRebuiltStaticChunksWithMorphTransitions(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& totalStaticEstimatedBytes, std::size_t& lastFrameTransitionUpdatedCount, std::uint64_t frameCounter,
    bool displayTimeEnabled, double currentDisplayTimeSeconds, std::span<const glm::vec4> missingChunks,
    std::span<const SurfaceChunkCacheKey> missingKeys, std::vector<CachedSurfaceChunkGeometry>& builtChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) {
    const std::size_t rebuiltCount = missingChunks.size();
    std::vector<bool> wantsMorph(rebuiltCount, false);
    std::vector<std::size_t> morphQueue;
    std::vector<std::size_t> unmarkedEligibleIndices;

    if (displayTimeEnabled) {
        morphQueue.reserve(rebuiltCount);
        unmarkedEligibleIndices.reserve(rebuiltCount);
        for (std::size_t index = 0U; index < rebuiltCount; ++index) {
            auto existing = staticEntries.find(missingKeys[index]);
            if (existing == staticEntries.end()) {
                continue;
            }
            advanceStaticChunkTransitionAndAccounting(missingKeys[index], existing->second, true,
                                                      currentDisplayTimeSeconds, totalStaticEstimatedBytes,
                                                      activeTransitionKeys, lastFrameTransitionUpdatedCount);
            if (!canMorphHeightfieldChunkReplacement(existing->second, builtChunks[index])) {
                continue;
            }
            const HeightfieldElevationTransitionDelta delta = measureHeightfieldElevationTransition(
                existing->second.heightfieldRoofWords, builtChunks[index].heightfieldRoofWords);
            const double conservativeDistanceMeters = computeConservativeChunkCameraDistanceMeters(
                missingChunks[index], delta.maximumElevationMeters, explorer, radiusMeters);
            const bool exceedsPixelThreshold =
                delta.maximumElevationDifferenceMeters > heightfieldTemporalTransitionMinimumElevationMeters &&
                (delta.maximumElevationDifferenceMeters / conservativeDistanceMeters) >
                    heightfieldTemporalTransitionMinimumAngularDeltaRadians;
            if (existing->second.transitionActive || exceedsPixelThreshold) {
                wantsMorph[index] = true;
                morphQueue.push_back(index);
            } else if (delta.maximumElevationDifferenceMeters > heightfieldTemporalTransitionConnectedEpsilonMeters) {
                unmarkedEligibleIndices.push_back(index);
            }
        }

        // Propagate lockstep morph eligibility across touching chunks in this batch so shared edges never split
        // between a snapping chunk and a morphing neighbor.
        for (std::size_t queueHead = 0U; queueHead < morphQueue.size(); ++queueHead) {
            const glm::vec4 frontierChunk = missingChunks[morphQueue[queueHead]];
            for (std::size_t slot = 0U; slot < unmarkedEligibleIndices.size();) {
                const std::size_t candidateIndex = unmarkedEligibleIndices[slot];
                if (surfaceChunkRectanglesTouchOrOverlap(frontierChunk, missingChunks[candidateIndex])) {
                    wantsMorph[candidateIndex] = true;
                    morphQueue.push_back(candidateIndex);
                    unmarkedEligibleIndices[slot] = unmarkedEligibleIndices.back();
                    unmarkedEligibleIndices.pop_back();
                } else {
                    ++slot;
                }
            }
        }

        // Re-anchor any adjacent already-transitioning chunk to the exact same start clock so staggered partial
        // tile arrivals preserve 0.000000 m shared-edge and ghost-border normal continuity on every frame.
        reanchorAdjacentActiveTransitions(staticEntries, activeTransitionKeys, totalStaticEstimatedBytes,
                                          lastFrameTransitionUpdatedCount, currentDisplayTimeSeconds, missingChunks,
                                          missingKeys, morphQueue);
    }

    staticEntries.reserve(staticEntries.size() + rebuiltCount);
    for (std::size_t index = 0U; index < rebuiltCount; ++index) {
        builtChunks[index].lastUsedFrame = frameCounter;
        builtChunks[index].geometryRevision = allocateNextSurfaceChunkGeometryRevision();
        auto existing = staticEntries.find(missingKeys[index]);
        if (existing != staticEntries.end()) {
            totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, existing->second.estimatedBytes);
            if (displayTimeEnabled && wantsMorph[index]) {
                std::vector<glm::vec4> sourceWords = std::move(existing->second.heightfieldRoofWords);
                std::vector<glm::vec4> targetWords = std::move(builtChunks[index].heightfieldRoofWords);
                existing->second = std::move(builtChunks[index]);
                existing->second.heightfieldRoofWords = sourceWords;
                existing->second.transitionSourceHeightfieldWords = std::move(sourceWords);
                existing->second.transitionTargetHeightfieldWords = std::move(targetWords);
                existing->second.transitionStartTimeSeconds = currentDisplayTimeSeconds;
                existing->second.transitionDurationSeconds = heightfieldTemporalTransitionDurationSeconds;
                existing->second.lastTransitionDisplayTimeSeconds = currentDisplayTimeSeconds;
                existing->second.transitionActive = true;
                existing->second.geometryRevision = allocateNextSurfaceChunkGeometryRevision();
                updateSurfaceChunkEstimatedBytesWithTransition(existing->second);
                activeTransitionKeys.insert(missingKeys[index]);
            } else {
                existing->second = std::move(builtChunks[index]);
                activeTransitionKeys.erase(missingKeys[index]);
            }
            totalStaticEstimatedBytes += existing->second.estimatedBytes;
        } else {
            const auto [iterator, inserted] = staticEntries.emplace(missingKeys[index], std::move(builtChunks[index]));
            if (inserted) {
                totalStaticEstimatedBytes += iterator->second.estimatedBytes;
            }
        }
    }
}

} // namespace derivean::render::world
