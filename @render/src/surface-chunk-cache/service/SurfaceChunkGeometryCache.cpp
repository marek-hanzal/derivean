// Cohesive static & dynamic surface chunk LRU geometry cache (662 lines): owns identity synchronization,
// selective live bolide & seismic invalidation, atomic cascade-version tile-footprint invalidation, lockstep
// display-time temporal heightfield cross-fading, dynamic flow base caching, and memory-bounded LRU eviction.
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <utility>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr std::size_t maximumStaticCacheEntries = 12'288U;
constexpr std::size_t maximumStaticCacheBytes = 192ULL * 1024ULL * 1024ULL;
constexpr std::size_t maximumDynamicBaseCacheEntries = 4'096U;

} // namespace

void SurfaceChunkGeometryCache::clear() noexcept {
    staticEntries_.clear();
    activeTransitionKeys_.clear();
    dynamicBases_.clear();
    lastDynamicKeys_.clear();
    totalStaticEstimatedBytes_ = 0U;
    lastFrameTransitionUpdatedCount_ = 0U;
    hasBaseIdentity_ = false;
    hasFlowAnchorIdentity_ = false;
    hasDynamicBaked_ = false;
    lastDynamicPatchRevision_ = 0U;
    lastLiveBolideLedgerRevision_ = 0U;
    lastLiveBolideThermalRevision_ = 0U;
    lastLiveSeismicLedgerRevision_ = 0U;
    lastLiveSeismicThermalRevision_ = 0U;
    ++cacheEpoch_;
}

void SurfaceChunkGeometryCache::synchronizeBaseIdentity(const SurfaceExplorer& explorer, double radiusMeters,
                                                        const SurfaceRelief* relief) noexcept {
    const SurfaceChunkCacheIdentity current = makeSurfaceChunkCacheIdentity(explorer, radiusMeters, relief);
    if (!hasBaseIdentity_ || !(current == baseIdentity_)) {
        clear();
        baseIdentity_ = current;
        hasBaseIdentity_ = true;
    }
}

namespace {

template <typename OverlapPredicate>
void applySelectiveOverlayCacheInvalidation(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>& dynamicBases,
    std::vector<SurfaceChunkCacheKey>& lastDynamicKeys, std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
    std::uint64_t& cacheEpoch, bool hasActiveOverlay, bool hadOverlayPreviously,
    bool CachedSurfaceChunkGeometry::* staticIncandescentFlag, bool CachedDynamicChunkBase::* dynamicIncandescentFlag,
    OverlapPredicate&& keyOverlapsOverlay) noexcept {
    if (!hasActiveOverlay) {
        if (hadOverlayPreviously) {
            staticEntries.clear();
            activeTransitionKeys.clear();
            dynamicBases.clear();
            lastDynamicKeys.clear();
            totalStaticEstimatedBytes = 0U;
            hasDynamicBaked = false;
            ++cacheEpoch;
        }
        return;
    }

    bool anyInvalidated = false;
    for (auto iterator = staticEntries.begin(); iterator != staticEntries.end();) {
        if (iterator->second.*staticIncandescentFlag || keyOverlapsOverlay(iterator->first)) {
            totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, iterator->second.estimatedBytes);
            activeTransitionKeys.erase(iterator->first);
            iterator = staticEntries.erase(iterator);
            anyInvalidated = true;
        } else {
            ++iterator;
        }
    }
    bool anyDynamicInvalidated = false;
    for (auto iterator = dynamicBases.begin(); iterator != dynamicBases.end();) {
        if (iterator->second.*dynamicIncandescentFlag || keyOverlapsOverlay(iterator->first)) {
            iterator = dynamicBases.erase(iterator);
            anyDynamicInvalidated = true;
            anyInvalidated = true;
        } else {
            ++iterator;
        }
    }
    if (anyDynamicInvalidated) {
        hasDynamicBaked = false;
        lastDynamicKeys.clear();
    }
    if (anyInvalidated) {
        ++cacheEpoch;
    }
}

void computePaddedChunkChartBounds(const SurfaceChunkCacheKey& key, glm::dvec2& minimumOut,
                                   glm::dvec2& maximumOut) noexcept {
    const double edgeMeters = static_cast<double>(key.edgeMeters);
    const double borderPaddingMeters = 2.0 * (edgeMeters / static_cast<double>(cellsPerSurfaceChunkSide));
    minimumOut = {static_cast<double>(key.westMeters) - borderPaddingMeters,
                  static_cast<double>(key.northMeters) - borderPaddingMeters};
    maximumOut = {static_cast<double>(key.westMeters) + edgeMeters + borderPaddingMeters,
                  static_cast<double>(key.northMeters) + edgeMeters + borderPaddingMeters};
}

template <typename CachedEntry>
void tagBakedIncandescentLiveOverlays(CachedEntry& entry, const SurfaceChunkCacheKey& key, const SurfaceRelief& relief,
                                      const SurfaceExplorer& explorer, double radiusMeters, bool hasLiveBolideCraters,
                                      bool hasLiveSeismicEdits) noexcept {
    entry.bakedWithIncandescentLiveBolide = false;
    entry.bakedWithIncandescentLiveSeismic = false;
    if (!hasLiveBolideCraters && !hasLiveSeismicEdits) {
        return;
    }
    glm::dvec2 minimumChart{};
    glm::dvec2 maximumChart{};
    computePaddedChunkChartBounds(key, minimumChart, maximumChart);
    if (hasLiveBolideCraters) {
        entry.bakedWithIncandescentLiveBolide = engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *relief.liveBolideCraters, explorer, radiusMeters, minimumChart, maximumChart, true);
    }
    if (hasLiveSeismicEdits) {
        entry.bakedWithIncandescentLiveSeismic = engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *relief.liveSeismicEdits, explorer, radiusMeters, minimumChart, maximumChart, true);
    }
}

} // namespace

void SurfaceChunkGeometryCache::synchronizeLiveBolideCraters(const SurfaceExplorer& explorer, double radiusMeters,
                                                             const SurfaceRelief* relief) noexcept {
    const auto* ledger =
        (relief != nullptr && relief->liveBolideCraters != nullptr) ? relief->liveBolideCraters.get() : nullptr;
    const std::uint64_t currentLedgerRevision = ledger != nullptr ? ledger->ledgerRevision : 0U;
    const std::uint64_t currentThermalRevision = ledger != nullptr ? ledger->thermalBucketRevision : 0U;
    if (currentLedgerRevision == lastLiveBolideLedgerRevision_ &&
        currentThermalRevision == lastLiveBolideThermalRevision_) {
        return;
    }
    const bool incandescentOnly = (currentLedgerRevision == lastLiveBolideLedgerRevision_);
    const bool hadCratersPreviously = lastLiveBolideLedgerRevision_ != 0U || lastLiveBolideThermalRevision_ != 0U;
    lastLiveBolideLedgerRevision_ = currentLedgerRevision;
    lastLiveBolideThermalRevision_ = currentThermalRevision;

    const bool hasActive = ledger != nullptr && engine::surfaceBolides::hasActiveLiveBolideCraters(ledger);
    applySelectiveOverlayCacheInvalidation(
        staticEntries_, activeTransitionKeys_, dynamicBases_, lastDynamicKeys_, totalStaticEstimatedBytes_,
        hasDynamicBaked_, cacheEpoch_, hasActive, hadCratersPreviously,
        &CachedSurfaceChunkGeometry::bakedWithIncandescentLiveBolide,
        &CachedDynamicChunkBase::bakedWithIncandescentLiveBolide, [&](const SurfaceChunkCacheKey& key) noexcept {
            glm::dvec2 minimumChart{};
            glm::dvec2 maximumChart{};
            computePaddedChunkChartBounds(key, minimumChart, maximumChart);
            return engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
                *ledger, explorer, radiusMeters, minimumChart, maximumChart, incandescentOnly);
        });
}

void SurfaceChunkGeometryCache::synchronizeLiveSeismicEdits(const SurfaceExplorer& explorer, double radiusMeters,
                                                            const SurfaceRelief* relief) noexcept {
    const auto* ledger =
        (relief != nullptr && relief->liveSeismicEdits != nullptr) ? relief->liveSeismicEdits.get() : nullptr;
    const std::uint64_t currentLedgerRevision = ledger != nullptr ? ledger->ledgerRevision : 0U;
    const std::uint64_t currentThermalRevision = ledger != nullptr ? ledger->thermalBucketRevision : 0U;
    if (currentLedgerRevision == lastLiveSeismicLedgerRevision_ &&
        currentThermalRevision == lastLiveSeismicThermalRevision_) {
        return;
    }
    const bool incandescentOnly = (currentLedgerRevision == lastLiveSeismicLedgerRevision_);
    const bool hadEditsPreviously = lastLiveSeismicLedgerRevision_ != 0U || lastLiveSeismicThermalRevision_ != 0U;
    lastLiveSeismicLedgerRevision_ = currentLedgerRevision;
    lastLiveSeismicThermalRevision_ = currentThermalRevision;

    const bool hasActive = ledger != nullptr && engine::seismicMechanics::hasActiveLiveSeismicEdits(ledger);
    applySelectiveOverlayCacheInvalidation(
        staticEntries_, activeTransitionKeys_, dynamicBases_, lastDynamicKeys_, totalStaticEstimatedBytes_,
        hasDynamicBaked_, cacheEpoch_, hasActive, hadEditsPreviously,
        &CachedSurfaceChunkGeometry::bakedWithIncandescentLiveSeismic,
        &CachedDynamicChunkBase::bakedWithIncandescentLiveSeismic, [&](const SurfaceChunkCacheKey& key) noexcept {
            glm::dvec2 minimumChart{};
            glm::dvec2 maximumChart{};
            computePaddedChunkChartBounds(key, minimumChart, maximumChart);
            return engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
                *ledger, explorer, radiusMeters, minimumChart, maximumChart, incandescentOnly);
        });
}

void SurfaceChunkGeometryCache::commitRebuiltStaticChunks(std::span<const glm::vec4> missingChunks,
                                                          std::span<const SurfaceChunkCacheKey> missingKeys,
                                                          std::vector<CachedSurfaceChunkGeometry>& builtChunks,
                                                          const SurfaceExplorer& explorer, double radiusMeters,
                                                          bool usesRegionalCascade, bool highSpeedFlight,
                                                          std::uint64_t afterBakeVersion) {
    const std::size_t rebuiltCount = missingChunks.size();
    std::vector<bool> wantsMorph(rebuiltCount, false);
    std::vector<std::size_t> morphQueue;
    std::vector<std::size_t> unmarkedEligibleIndices;

    if (displayTimeEnabled_) {
        morphQueue.reserve(rebuiltCount);
        unmarkedEligibleIndices.reserve(rebuiltCount);
        for (std::size_t index = 0U; index < rebuiltCount; ++index) {
            auto existing = staticEntries_.find(missingKeys[index]);
            if (existing == staticEntries_.end()) {
                continue;
            }
            if (existing->second.transitionActive) {
                const std::size_t previousBytes = existing->second.estimatedBytes;
                if (advanceHeightfieldChunkTransition(existing->second, currentDisplayTimeSeconds_)) {
                    ++lastFrameTransitionUpdatedCount_;
                }
                if (!existing->second.transitionActive) {
                    totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, previousBytes);
                    updateSurfaceChunkEstimatedBytesWithTransition(existing->second);
                    totalStaticEstimatedBytes_ += existing->second.estimatedBytes;
                    activeTransitionKeys_.erase(missingKeys[index]);
                }
            }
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
        if (!morphQueue.empty() && !activeTransitionKeys_.empty()) {
            std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> rebuiltKeySet(missingKeys.begin(),
                                                                                             missingKeys.end());
            std::vector<SurfaceChunkCacheKey> remainingActiveKeys;
            remainingActiveKeys.reserve(activeTransitionKeys_.size());
            for (const SurfaceChunkCacheKey& activeKey : activeTransitionKeys_) {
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
                    auto candidateIterator = staticEntries_.find(candidateKey);
                    if (candidateIterator == staticEntries_.end() || !candidateIterator->second.transitionActive ||
                        candidateIterator->second.roofKind != SurfaceChunkRoofKind::Heightfield ||
                        candidateIterator->second.heightfieldRoofWords.size() < heightfieldSurfaceChunkDrawWords) {
                        activeTransitionKeys_.erase(candidateKey);
                        remainingActiveKeys[slot] = remainingActiveKeys.back();
                        remainingActiveKeys.pop_back();
                        continue;
                    }
                    const glm::vec4 candidateChunk = candidateIterator->second.heightfieldRoofWords[0U];
                    if (!surfaceChunkRectanglesTouchOrOverlap(frontierChunk, candidateChunk)) {
                        ++slot;
                        continue;
                    }
                    const std::size_t previousBytes = candidateIterator->second.estimatedBytes;
                    if (advanceHeightfieldChunkTransition(candidateIterator->second, currentDisplayTimeSeconds_)) {
                        ++lastFrameTransitionUpdatedCount_;
                    }
                    if (candidateIterator->second.transitionActive) {
                        candidateIterator->second.transitionSourceHeightfieldWords =
                            candidateIterator->second.heightfieldRoofWords;
                        candidateIterator->second.transitionStartTimeSeconds = currentDisplayTimeSeconds_;
                        candidateIterator->second.transitionDurationSeconds =
                            heightfieldTemporalTransitionDurationSeconds;
                        candidateIterator->second.lastTransitionDisplayTimeSeconds = currentDisplayTimeSeconds_;
                        frontierChunks.push_back(candidateChunk);
                    } else {
                        totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, previousBytes);
                        updateSurfaceChunkEstimatedBytesWithTransition(candidateIterator->second);
                        totalStaticEstimatedBytes_ += candidateIterator->second.estimatedBytes;
                        activeTransitionKeys_.erase(candidateKey);
                    }
                    remainingActiveKeys[slot] = remainingActiveKeys.back();
                    remainingActiveKeys.pop_back();
                }
            }
        }
    }

    staticEntries_.reserve(staticEntries_.size() + rebuiltCount);
    for (std::size_t index = 0U; index < rebuiltCount; ++index) {
        builtChunks[index].lastUsedFrame = frameCounter_;
        if (usesRegionalCascade && !highSpeedFlight) {
            builtChunks[index].bakedCascadeVersion = afterBakeVersion;
        }
        auto existing = staticEntries_.find(missingKeys[index]);
        if (existing != staticEntries_.end()) {
            totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, existing->second.estimatedBytes);
            if (displayTimeEnabled_ && wantsMorph[index]) {
                std::vector<glm::vec4> sourceWords = std::move(existing->second.heightfieldRoofWords);
                std::vector<glm::vec4> targetWords = std::move(builtChunks[index].heightfieldRoofWords);
                existing->second = std::move(builtChunks[index]);
                existing->second.heightfieldRoofWords = sourceWords;
                existing->second.transitionSourceHeightfieldWords = std::move(sourceWords);
                existing->second.transitionTargetHeightfieldWords = std::move(targetWords);
                existing->second.transitionStartTimeSeconds = currentDisplayTimeSeconds_;
                existing->second.transitionDurationSeconds = heightfieldTemporalTransitionDurationSeconds;
                existing->second.lastTransitionDisplayTimeSeconds = currentDisplayTimeSeconds_;
                existing->second.transitionActive = true;
                updateSurfaceChunkEstimatedBytesWithTransition(existing->second);
                activeTransitionKeys_.insert(missingKeys[index]);
            } else {
                existing->second = std::move(builtChunks[index]);
                activeTransitionKeys_.erase(missingKeys[index]);
            }
            totalStaticEstimatedBytes_ += existing->second.estimatedBytes;
        } else {
            const auto [iterator, inserted] = staticEntries_.emplace(missingKeys[index], std::move(builtChunks[index]));
            if (inserted) {
                totalStaticEstimatedBytes_ += iterator->second.estimatedBytes;
            }
        }
    }
}

void SurfaceChunkGeometryCache::resolveStaticChunks(std::span<const glm::vec4> staticChunks,
                                                    const SurfaceExplorer& explorer, double radiusMeters,
                                                    const SurfaceRelief* relief, core::WorkQueue* workQueue,
                                                    std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut,
                                                    std::size_t& remeshedCountOut, bool* anyTransitionUpdatedOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, relief);
    resolvedEntriesOut.clear();
    resolvedEntriesOut.reserve(staticChunks.size());

    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;
    const bool usesRegionalCascade = planetaryUsesRegionalCascade(planetary);
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    const bool hasLiveBolideCraters =
        relief != nullptr && engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get());
    const bool hasLiveSeismicEdits =
        relief != nullptr && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get());
    const ChunkMagmaCrustContext magmaCrustContext =
        relief != nullptr ? makeChunkMagmaCrustContext(*relief, planetary, radiusMeters) : ChunkMagmaCrustContext{};
    const bool hasMoltenPlanetarySurface =
        magmaCrustContext.enabled &&
        planetaryHasAnyMoltenSurface(planetary, magmaCrustContext.solidusTemperatureKelvin);
    const bool uniformPlanet = planetary == nullptr || (!hasLiveBolideCraters && !hasLiveSeismicEdits &&
                                                        !hasMoltenPlanetarySurface && planetary->isUniformElevation &&
                                                        planetary->isUniformTemperature && planetary->isUniformAlbedo);
    remeshedCountOut = 0U;
    lastFrameTransitionUpdatedCount_ = 0U;

    constexpr std::size_t maximumConsistencyPasses = 4U;
    constexpr std::size_t maximumStaggeredMagmaCrustRefreshesPerFrame = 24U;
    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    std::vector<std::size_t> staleMagmaChunkIndices;
    for (std::size_t passIndex = 0U; passIndex < maximumConsistencyPasses; ++passIndex) {
        const std::uint64_t snapshotCascadeVersion = 0U;
        missingChunks.clear();
        missingKeys.clear();
        staleMagmaChunkIndices.clear();
        for (std::size_t chunkIndex = 0U; chunkIndex < staticChunks.size(); ++chunkIndex) {
            const glm::vec4 chunk = staticChunks[chunkIndex];
            const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
            auto iterator = staticEntries_.find(key);
            const bool needsRebuild =
                iterator == staticEntries_.end() ||
                regionalCascadeFootprintRequiresRebuild(
                    planetary, highSpeedFlight, snapshotCascadeVersion, iterator->second.touchedCascadeTileKeys,
                    iterator->second.bakedCascadeVersion, iterator->second.bakedCascadePresenceHash,
                    iterator->second.bakedWithNonBlockingFallback);
            if (needsRebuild) {
                missingChunks.push_back(chunk);
                missingKeys.push_back(key);
            } else if (passIndex == 0U && magmaCrustContext.enabled && iterator->second.bakedWithMagmaCrust &&
                       iterator->second.bakedMagmaCrustEpoch !=
                           computeStaticChunkMagmaCrustEpoch(chunk.z, magmaCrustContext.elapsedSeconds)) {
                staleMagmaChunkIndices.push_back(chunkIndex);
            }
        }
        if (!staleMagmaChunkIndices.empty()) {
            std::ranges::sort(staleMagmaChunkIndices, [&](std::size_t firstIndex, std::size_t secondIndex) noexcept {
                return staticChunks[firstIndex].z < staticChunks[secondIndex].z;
            });
            const std::size_t refreshLimit =
                std::min(staleMagmaChunkIndices.size(), maximumStaggeredMagmaCrustRefreshesPerFrame);
            for (std::size_t slot = 0U; slot < refreshLimit; ++slot) {
                const glm::vec4 chunk = staticChunks[staleMagmaChunkIndices[slot]];
                missingChunks.push_back(chunk);
                missingKeys.push_back(makeSurfaceChunkCacheKey(chunk));
            }
        }

        if (!missingChunks.empty()) {
            remeshedCountOut += missingChunks.size();
            std::vector<CachedSurfaceChunkGeometry> builtChunks(missingChunks.size());
            if (uniformPlanet) {
                const glm::vec3 uniformAlbedo = planetary != nullptr ? readPlanetaryCellMatteAlbedoRgb(*planetary, 0U)
                                                                     : defaultMatteSurfaceAlbedoRgb;
                const SampledSurfaceCell uniformCell{
                    .column = planetary != nullptr ? planetary->cellColumns.front()
                              : relief != nullptr  ? relief->reference
                                                   : SurfaceVoxelColumn{},
                    .surfaceTemperatureKelvin =
                        planetary != nullptr ? readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f,
                    .matteAlbedoRgb = uniformAlbedo,
                    .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(uniformAlbedo),
                };
                for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
                    bakeUniformSurfaceChunk(builtChunks[index], missingChunks[index], uniformCell);
                }
            } else {
                // Schedule coarsest (slowest) chunks first (LPT) so worker tails stay balanced on reanchor spikes
                // while still writing each output to its deterministic chunkIndex slot.
                std::vector<std::size_t> scheduledIndices(missingChunks.size());
                for (std::size_t slot = 0U; slot < missingChunks.size(); ++slot) {
                    scheduledIndices[slot] = slot;
                }
                if (missingChunks.size() >= 8U) {
                    std::ranges::sort(scheduledIndices, [&](std::size_t firstIndex, std::size_t secondIndex) noexcept {
                        return missingChunks[firstIndex].z > missingChunks[secondIndex].z;
                    });
                }
                runParallelChunkRange(scheduledIndices.size(), workQueue, [&](std::size_t slot) {
                    const std::size_t chunkIndex = scheduledIndices[slot];
                    const SurfaceChunkSampling sampling = planSurfaceChunkSampling(
                        missingChunks[chunkIndex], *relief, *planetary, explorer, radiusMeters, true);
                    bakePlanetarySurfaceChunk(builtChunks[chunkIndex], sampling, *relief, *planetary, explorer,
                                              radiusMeters, true);
                    tagBakedIncandescentLiveOverlays(builtChunks[chunkIndex], missingKeys[chunkIndex], *relief,
                                                     explorer, radiusMeters, hasLiveBolideCraters, hasLiveSeismicEdits);
                });
            }

            const std::uint64_t afterBakeVersion = 0U;
            commitRebuiltStaticChunks(missingChunks, missingKeys, builtChunks, explorer, radiusMeters,
                                      usesRegionalCascade, highSpeedFlight, afterBakeVersion);
            evictStaticEntriesIfNeeded();
        }

        break;
    }

    for (const glm::vec4 chunk : staticChunks) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = staticEntries_.find(key);
        if (iterator != staticEntries_.end()) {
            iterator->second.lastUsedFrame = frameCounter_;
            if (iterator->second.transitionActive) {
                const std::size_t previousBytes = iterator->second.estimatedBytes;
                bool updated = false;
                if (displayTimeEnabled_) {
                    updated = advanceHeightfieldChunkTransition(iterator->second, currentDisplayTimeSeconds_);
                } else {
                    finishHeightfieldChunkTransitionToTarget(iterator->second, currentDisplayTimeSeconds_);
                    updated = true;
                }
                if (updated) {
                    ++lastFrameTransitionUpdatedCount_;
                }
                if (!iterator->second.transitionActive) {
                    totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, previousBytes);
                    updateSurfaceChunkEstimatedBytesWithTransition(iterator->second);
                    totalStaticEstimatedBytes_ += iterator->second.estimatedBytes;
                    activeTransitionKeys_.erase(key);
                }
            }
            resolvedEntriesOut.push_back(&iterator->second);
        }
    }
    if (anyTransitionUpdatedOut != nullptr) {
        *anyTransitionUpdatedOut = lastFrameTransitionUpdatedCount_ > 0U;
    }
}

void SurfaceChunkGeometryCache::resolveDynamicChunks(
    std::span<const glm::vec4> dynamicCandidates, const SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceRelief& relief, const LocalSurfaceFlowSnapshot& localFlow, core::WorkQueue* workQueue,
    std::vector<glm::vec4>& staticFallbackChunksOut, std::vector<CachedSurfaceChunkGeometry>& dynamicBakedStorage,
    std::vector<const CachedSurfaceChunkGeometry*>& resolvedDynamicEntriesOut, std::size_t& remeshedDynamicCountOut,
    bool& dynamicGeometryChangedOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, &relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, &relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, &relief);
    staticFallbackChunksOut.clear();
    resolvedDynamicEntriesOut.clear();
    remeshedDynamicCountOut = 0U;
    dynamicGeometryChangedOut = false;

    const DynamicFlowAnchorIdentity anchorIdentity = makeDynamicFlowAnchorIdentity(localFlow);
    if (!hasFlowAnchorIdentity_ || !(anchorIdentity == flowAnchorIdentity_)) {
        dynamicBases_.clear();
        lastDynamicKeys_.clear();
        flowAnchorIdentity_ = anchorIdentity;
        hasFlowAnchorIdentity_ = true;
        hasDynamicBaked_ = false;
        lastDynamicPatchRevision_ = 0U;
    }

    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    for (const glm::vec4 chunk : dynamicCandidates) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        if (!dynamicBases_.contains(key)) {
            missingChunks.push_back(chunk);
            missingKeys.push_back(key);
        }
    }

    const PlanetarySurfaceRelief* planetary =
        relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells) ? &*relief.planetaryCells
                                                                                        : nullptr;
    if (!missingChunks.empty()) {
        const bool hasLiveBolideCraters =
            engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get());
        const bool hasLiveSeismicEdits =
            engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
        std::vector<CachedDynamicChunkBase> builtBases(missingChunks.size());
        runParallelChunkRange(missingChunks.size(), workQueue, [&](std::size_t index) {
            buildDynamicChunkBase(builtBases[index], missingChunks[index], relief, planetary, localFlow, explorer,
                                  radiusMeters);
            tagBakedIncandescentLiveOverlays(builtBases[index], missingKeys[index], relief, explorer, radiusMeters,
                                             hasLiveBolideCraters, hasLiveSeismicEdits);
        });
        dynamicBases_.reserve(dynamicBases_.size() + missingChunks.size());
        for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
            builtBases[index].lastUsedFrame = frameCounter_;
            dynamicBases_.emplace(missingKeys[index], std::move(builtBases[index]));
        }
        evictDynamicBasesIfNeeded();
    }

    std::vector<SurfaceChunkCacheKey> activeKeys;
    std::vector<const CachedDynamicChunkBase*> activeBases;
    activeKeys.reserve(dynamicCandidates.size());
    activeBases.reserve(dynamicCandidates.size());
    for (const glm::vec4 chunk : dynamicCandidates) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = dynamicBases_.find(key);
        if (iterator == dynamicBases_.end()) {
            continue;
        }
        iterator->second.lastUsedFrame = frameCounter_;
        if (!iterator->second.hasAnyBlendedCell) {
            staticFallbackChunksOut.push_back(chunk);
        } else {
            activeKeys.push_back(key);
            activeBases.push_back(&iterator->second);
        }
    }

    if (hasDynamicBaked_ && lastDynamicPatchRevision_ == localFlow.patchRevision && lastDynamicKeys_ == activeKeys &&
        dynamicBakedStorage.size() == activeBases.size()) {
        resolvedDynamicEntriesOut.reserve(dynamicBakedStorage.size());
        for (const auto& entry : dynamicBakedStorage) {
            resolvedDynamicEntriesOut.push_back(&entry);
        }
        return;
    }

    dynamicBakedStorage.resize(activeBases.size());
    runParallelChunkRange(activeBases.size(), workQueue, [&](std::size_t index) {
        bakeDynamicFlowChunkFromBase(dynamicBakedStorage[index], *activeBases[index], relief, planetary, localFlow,
                                     explorer, radiusMeters);
    });
    resolvedDynamicEntriesOut.reserve(dynamicBakedStorage.size());
    for (const auto& entry : dynamicBakedStorage) {
        resolvedDynamicEntriesOut.push_back(&entry);
    }
    remeshedDynamicCountOut = activeBases.size();
    lastDynamicPatchRevision_ = localFlow.patchRevision;
    lastDynamicKeys_ = std::move(activeKeys);
    hasDynamicBaked_ = true;
    dynamicGeometryChangedOut = true;
}

void SurfaceChunkGeometryCache::evictStaticEntriesIfNeeded() {
    if (staticEntries_.size() <= maximumStaticCacheEntries && totalStaticEstimatedBytes_ <= maximumStaticCacheBytes) {
        return;
    }
    evictLeastRecentlyUsedEntries(
        staticEntries_, frameCounter_,
        [&]() noexcept {
            return staticEntries_.size() <= (maximumStaticCacheEntries * 3U) / 4U &&
                   totalStaticEstimatedBytes_ <= (maximumStaticCacheBytes * 3U) / 4U;
        },
        [&](const CachedSurfaceChunkGeometry& entry) noexcept {
            totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, entry.estimatedBytes);
        });
    if (!activeTransitionKeys_.empty()) {
        std::erase_if(activeTransitionKeys_, [&](const SurfaceChunkCacheKey& key) noexcept {
            const auto iterator = staticEntries_.find(key);
            return iterator == staticEntries_.end() || !iterator->second.transitionActive;
        });
    }
}

void SurfaceChunkGeometryCache::evictDynamicBasesIfNeeded() {
    if (dynamicBases_.size() <= maximumDynamicBaseCacheEntries) {
        return;
    }
    evictLeastRecentlyUsedEntries(
        dynamicBases_, frameCounter_,
        [&]() noexcept {
            return dynamicBases_.size() <= (maximumDynamicBaseCacheEntries * 3U) / 4U;
        },
        [](const CachedDynamicChunkBase&) noexcept {
        });
}

} // namespace derivean::render::world
