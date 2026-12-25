#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"

#include "surface-chunk-cache/fn/AdvanceSurfaceChunkMorphTransitions.hpp"
#include "surface-chunk-cache/fn/BakeMissingStaticSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"
#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"
#include "surface-chunk-cache/fn/PopulateMissingDynamicChunkBases.hpp"
#include "surface-chunk-cache/fn/ResolveDynamicStaticOpaquePass.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <limits>
#include <utility>

namespace derivean::render::world {

void SurfaceChunkGeometryCache::clear() noexcept {
    staticEntries_.clear();
    activeTransitionKeys_.clear();
    dynamicBases_.clear();
    dynamicBakedEntries_.clear();
    lastDynamicKeys_.clear();
    lastStaticFallbackAncestors_.clear();
    lastDeferredDynamicKeys_.clear();
    totalStaticEstimatedBytes_ = lastFrameTransitionUpdatedCount_ = 0U;
    hasBaseIdentity_ = hasFlowAnchorIdentity_ = hasDynamicBaked_ = progressiveStreamingArmed_ =
        lastFrameHadDeferredStaticChunks_ = false;
    lastDynamicPatchRevision_ = lastLiveBolideLedgerRevision_ = lastLiveBolideThermalRevision_ =
        lastLiveSeismicLedgerRevision_ = lastLiveSeismicThermalRevision_ = flowAnchorGeneration_ = 0U;
    lastFlowFluidKind_ = engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    lastFlowAmbientSolidusKelvin_ = lastFlowAmbientLiquidusKelvin_ = lastFlowAmbientPercolation_ = 0.0;
    ++cacheEpoch_;
}

void SurfaceChunkGeometryCache::synchronizeBaseIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        double radiusMeters,
                                                        const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    const SurfaceChunkCacheIdentity current =
        makeSurfaceChunkCacheIdentity(explorer, radiusMeters, relief, currentLandingGeneration_);
    if (!hasBaseIdentity_ || !(current == baseIdentity_)) {
        const bool preserveProgressiveArming =
            hasBaseIdentity_ && progressiveStreamingArmed_ && isChartReanchorIdentityTransition(baseIdentity_, current);
        clear();
        baseIdentity_ = current;
        hasBaseIdentity_ = true;
        progressiveStreamingArmed_ = preserveProgressiveArming;
    }
}

void SurfaceChunkGeometryCache::synchronizeLiveBolideCraters(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    synchronizeLiveBolideOverlayCache(staticEntries_, activeTransitionKeys_, dynamicBases_, dynamicBakedEntries_,
                                      lastDynamicKeys_, totalStaticEstimatedBytes_, hasDynamicBaked_, cacheEpoch_,
                                      lastLiveBolideLedgerRevision_, lastLiveBolideThermalRevision_, explorer,
                                      radiusMeters, relief);
}

void SurfaceChunkGeometryCache::synchronizeLiveSeismicEdits(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    synchronizeLiveSeismicOverlayCache(staticEntries_, activeTransitionKeys_, dynamicBases_, dynamicBakedEntries_,
                                       lastDynamicKeys_, totalStaticEstimatedBytes_, hasDynamicBaked_, cacheEpoch_,
                                       lastLiveSeismicLedgerRevision_, lastLiveSeismicThermalRevision_, explorer,
                                       radiusMeters, relief);
}

void SurfaceChunkGeometryCache::resolveStaticChunks(
    std::span<const glm::vec4> staticChunks, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
    std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut, std::size_t& remeshedCountOut,
    bool* anyTransitionUpdatedOut, std::span<const SurfaceChunkCacheKey> activeExternalCutKeys) {
    synchronizeBaseIdentity(explorer, radiusMeters, relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, relief);
    resolvedEntriesOut.clear();
    resolvedEntriesOut.reserve(staticChunks.size());
    lastStaticFallbackAncestors_.clear();
    lastFrameHadDeferredStaticChunks_ = !lastDeferredDynamicKeys_.empty();

    const ResolvedStaticSurfaceContext context = resolveStaticSurfaceContext(relief, radiusMeters);
    remeshedCountOut = 0U;
    lastFrameTransitionUpdatedCount_ = 0U;

    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    std::vector<CachedSurfaceChunkGeometry*> warmResolvedEntries;
    collectMissingAndStaleStaticSurfaceChunks(staticChunks, staticEntries_, context.magmaCrustContext, missingChunks,
                                              missingKeys, &warmResolvedEntries);

    const auto bakeAndCommitBatch = [&](std::span<const glm::vec4> batchChunks,
                                        std::span<const SurfaceChunkCacheKey> batchKeys) {
        if (batchChunks.empty()) {
            return;
        }
        remeshedCountOut += batchChunks.size();
        synchronizeRebuiltStaticChunkHeaders(batchChunks, batchKeys, staticEntries_);
        std::vector<CachedSurfaceChunkGeometry> builtChunks;
        bakeMissingStaticSurfaceChunks(batchChunks, batchKeys, explorer, radiusMeters, relief, context.planetary,
                                       context.uniformPlanet, context.hasLiveBolideCraters, context.hasLiveSeismicEdits,
                                       workQueue, builtChunks);
        commitRebuiltStaticChunksWithMorphTransitions(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                                      lastFrameTransitionUpdatedCount_, frameCounter_,
                                                      displayTimeEnabled_, currentDisplayTimeSeconds_, batchChunks,
                                                      batchKeys, builtChunks, explorer, radiusMeters);
    };

    const bool useProgressiveBudget = allowProgressiveStreaming_ && progressiveStreamingArmed_ &&
                                      !context.uniformPlanet &&
                                      missingChunks.size() > staticProgressiveChunkBudgetPerFrame;
    if (!missingChunks.empty()) {
        if (useProgressiveBudget) {
            bakeMissingStaticChunksProgressively(missingChunks, missingKeys, staticEntries_, lastDeferredDynamicKeys_,
                                                 explorer.chartMeters, bakeAndCommitBatch, activeExternalCutKeys);
        } else {
            bakeAndCommitBatch(missingChunks, missingKeys);
        }
        const auto emitResolvedEntry = [&](const SurfaceChunkCacheKey& key, CachedSurfaceChunkGeometry& entry,
                                           glm::vec4 chunk) {
            entry.lastUsedFrame = frameCounter_;
            static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(entry, chunk));
            advanceStaticChunkTransitionAndAccounting(key, entry, displayTimeEnabled_, currentDisplayTimeSeconds_,
                                                      totalStaticEstimatedBytes_, activeTransitionKeys_,
                                                      lastFrameTransitionUpdatedCount_);
            resolvedEntriesOut.push_back(&entry);
        };
        // Resolve the active render cut and pin every rendered chunk (+ cached ancestor chains whenever LRU eviction
        // is about to run) strictly BEFORE eviction so warm visible chunks or fallback ancestors are never deleted.
        const std::uint64_t evictionPinFrameCounter =
            needsStaticSurfaceChunkEviction(staticEntries_.size(), totalStaticEstimatedBytes_) ? frameCounter_ : 0U;
        SurfaceChunkKeySet combinedCutSet;
        std::uint32_t combinedEdgeMask = 0U;
        resolveStaticChunksWithProgressiveFallback(staticChunks, staticEntries_, emitResolvedEntry,
                                                   &lastStaticFallbackAncestors_, evictionPinFrameCounter,
                                                   activeExternalCutKeys, &combinedCutSet, &combinedEdgeMask);
        synchronizeSurvivingDynamicEdgeFlagsWithFallbackCut(activeExternalCutKeys, lastStaticFallbackAncestors_,
                                                            combinedCutSet, combinedEdgeMask, dynamicBases_,
                                                            dynamicBakedEntries_);
        evictStaticSurfaceChunkEntriesIfNeeded(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                               frameCounter_);
        if (useProgressiveBudget && hasUnbakedStaticSurfaceChunkKey(missingKeys, staticEntries_)) {
            lastFrameHadDeferredStaticChunks_ = true;
        }
    } else {
        emitWarmResolvedStaticSurfaceEntries(
            staticChunks, warmResolvedEntries, frameCounter_, displayTimeEnabled_, currentDisplayTimeSeconds_,
            totalStaticEstimatedBytes_, activeTransitionKeys_, lastFrameTransitionUpdatedCount_, resolvedEntriesOut);
    }
    if (allowProgressiveStreaming_) {
        progressiveStreamingArmed_ = true;
    }
    lastDeferredDynamicKeys_.clear();
    if (anyTransitionUpdatedOut != nullptr) {
        *anyTransitionUpdatedOut = lastFrameTransitionUpdatedCount_ > 0U;
    }
}

void SurfaceChunkGeometryCache::resolveDynamicChunks(
    std::span<const glm::vec4> dynamicCandidates, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, core::WorkQueue* workQueue,
    std::vector<glm::vec4>& staticFallbackChunksOut,
    std::vector<const CachedSurfaceChunkGeometry*>& resolvedDynamicEntriesOut, std::size_t& remeshedDynamicCountOut,
    bool& dynamicGeometryChangedOut, std::vector<const CachedSurfaceChunkGeometry*>* resolvedStaticOpaqueEntriesOut,
    bool skipDynamicWaterPass) {
    synchronizeBaseIdentity(explorer, radiusMeters, &relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, &relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, &relief);
    staticFallbackChunksOut.clear();
    resolvedDynamicEntriesOut.clear();
    lastDeferredDynamicKeys_.clear();
    if (resolvedStaticOpaqueEntriesOut != nullptr) {
        resolvedStaticOpaqueEntriesOut->clear();
    }
    remeshedDynamicCountOut = 0U;
    dynamicGeometryChangedOut = false;

    synchronizeDynamicFlowAnchorState(
        localFlow, dynamicBases_, dynamicBakedEntries_, lastDynamicKeys_, flowAnchorIdentity_, hasFlowAnchorIdentity_,
        lastFlowFluidKind_, lastFlowAmbientSolidusKelvin_, lastFlowAmbientLiquidusKelvin_, lastFlowAmbientPercolation_,
        flowAnchorGeneration_, hasDynamicBaked_, lastDynamicPatchRevision_);

    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
            ? &*relief.planetaryCells
            : nullptr;
    const std::size_t maximumNewBases = (allowProgressiveStreaming_ && progressiveStreamingArmed_)
                                            ? dynamicBaseProgressiveBudgetPerFrame
                                            : std::numeric_limits<std::size_t>::max();
    populateMissingDynamicSurfaceChunkBases(dynamicCandidates, dynamicBases_, dynamicBakedEntries_, frameCounter_,
                                            flowAnchorGeneration_, explorer, radiusMeters, relief, planetary, localFlow,
                                            workQueue, maximumNewBases);

    std::vector<SurfaceChunkCacheKey> activeKeys;
    std::vector<glm::vec4> activeChunks;
    std::vector<const CachedDynamicChunkBase*> activeBases;
    partitionDynamicChunkCandidates(dynamicCandidates, frameCounter_, dynamicBases_, staticFallbackChunksOut,
                                    activeKeys, activeChunks, activeBases, &lastDeferredDynamicKeys_);
    if (skipDynamicWaterPass && localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        collectStaticOpaqueEntriesWhenWaterPassSkipped(activeChunks, activeBases, staticFallbackChunksOut,
                                                       resolvedStaticOpaqueEntriesOut);
        dynamicGeometryChangedOut = !lastDynamicKeys_.empty();
        lastDynamicKeys_.clear();
        hasDynamicBaked_ = false;
        return;
    }

    std::vector<std::size_t> missingIndices;
    std::vector<bool> missingActiveFluidFlags;
    collectStaleDynamicChunkBakeIndices(activeKeys, activeBases, dynamicBakedEntries_, localFlow, frameCounter_,
                                        hasDynamicBaked_, lastDynamicPatchRevision_, missingIndices,
                                        missingActiveFluidFlags);
    const bool omitCachedStaticOpaquePass = (resolvedStaticOpaqueEntriesOut != nullptr);
    if (!missingIndices.empty()) {
        std::vector<CachedSurfaceChunkGeometry> builtChunks(missingIndices.size());
        runParallelChunkRange(missingIndices.size(), workQueue, [&](std::size_t missingSlot) {
            const std::size_t activeIndex = missingIndices[missingSlot];
            bakeDynamicFlowChunkFromBase(builtChunks[missingSlot], *activeBases[activeIndex], relief, planetary,
                                         localFlow, explorer, radiusMeters, missingActiveFluidFlags[missingSlot],
                                         omitCachedStaticOpaquePass);
        });
        commitBakedDynamicSurfaceChunks(missingIndices, missingActiveFluidFlags, activeKeys, builtChunks, frameCounter_,
                                        localFlow.patchRevision, dynamicBakedEntries_);
        evictDynamicBakedSurfaceChunkEntriesIfNeeded(dynamicBakedEntries_, frameCounter_);
    }
    const bool anyDynamicHeaderUpdated =
        resolveSynchronizedDynamicEntries(activeKeys, activeChunks, dynamicBakedEntries_, resolvedDynamicEntriesOut);
    if (resolvedStaticOpaqueEntriesOut != nullptr) {
        collectDecoupledDynamicStaticOpaqueEntries(resolvedDynamicEntriesOut, activeBases,
                                                   *resolvedStaticOpaqueEntriesOut);
    }
    remeshedDynamicCountOut = missingIndices.size();
    dynamicGeometryChangedOut = !hasDynamicBaked_ || lastDynamicPatchRevision_ != localFlow.patchRevision ||
                                !missingIndices.empty() || anyDynamicHeaderUpdated || lastDynamicKeys_ != activeKeys;
    lastDynamicPatchRevision_ = localFlow.patchRevision;
    lastDynamicKeys_ = std::move(activeKeys);
    hasDynamicBaked_ = true;
}

} // namespace derivean::render::world
