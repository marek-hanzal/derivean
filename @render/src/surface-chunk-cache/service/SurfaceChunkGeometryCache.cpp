#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AdvanceSurfaceChunkMorphTransitions.hpp"
#include "surface-chunk-cache/fn/BakeMissingStaticSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"
#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"
#include "surface-chunk-cache/fn/PopulateMissingDynamicChunkBases.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <utility>

namespace derivean::render::world {

void SurfaceChunkGeometryCache::clear() noexcept {
    staticEntries_.clear();
    activeTransitionKeys_.clear();
    dynamicBases_.clear();
    dynamicBakedEntries_.clear();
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
    flowAnchorGeneration_ = 0U;
    lastFlowFluidKind_ = engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    lastFlowAmbientSolidusKelvin_ = 0.0;
    lastFlowAmbientLiquidusKelvin_ = 0.0;
    lastFlowAmbientPercolation_ = 0.0;
    ++cacheEpoch_;
}

void SurfaceChunkGeometryCache::synchronizeBaseIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        double radiusMeters,
                                                        const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    const SurfaceChunkCacheIdentity current = makeSurfaceChunkCacheIdentity(explorer, radiusMeters, relief);
    if (!hasBaseIdentity_ || !(current == baseIdentity_)) {
        clear();
        baseIdentity_ = current;
        hasBaseIdentity_ = true;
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

void SurfaceChunkGeometryCache::resolveStaticChunks(std::span<const glm::vec4> staticChunks,
                                                    const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                    double radiusMeters,
                                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                                    core::WorkQueue* workQueue,
                                                    std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut,
                                                    std::size_t& remeshedCountOut, bool* anyTransitionUpdatedOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, relief);
    resolvedEntriesOut.clear();
    resolvedEntriesOut.reserve(staticChunks.size());

    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells &&
                engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;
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

    evictStaleStaticWaterHeightfieldSkirts(staticChunks, planetary, staticEntries_, activeTransitionKeys_,
                                           totalStaticEstimatedBytes_);

    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    std::vector<CachedSurfaceChunkGeometry*> warmResolvedEntries;
    collectMissingAndStaleStaticSurfaceChunks(
        staticChunks, staticEntries_, magmaCrustContext, missingChunks, missingKeys, &warmResolvedEntries,
        !uniformPlanet && canUseHighSpeedFineHeightfield(explorer, relief, planetary));

    if (!missingChunks.empty()) {
        remeshedCountOut = missingChunks.size();
        synchronizeRebuiltStaticChunkHeaders(missingChunks, missingKeys, staticEntries_);
        std::vector<CachedSurfaceChunkGeometry> builtChunks;
        bakeMissingStaticSurfaceChunks(missingChunks, missingKeys, explorer, radiusMeters, relief, planetary,
                                       uniformPlanet, hasLiveBolideCraters, hasLiveSeismicEdits, workQueue,
                                       builtChunks);
        commitRebuiltStaticChunksWithMorphTransitions(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                                      lastFrameTransitionUpdatedCount_, frameCounter_,
                                                      displayTimeEnabled_, currentDisplayTimeSeconds_, missingChunks,
                                                      missingKeys, builtChunks, explorer, radiusMeters);
        evictStaticSurfaceChunkEntriesIfNeeded(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                               frameCounter_);
        for (const glm::vec4 chunk : staticChunks) {
            const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
            auto iterator = staticEntries_.find(key);
            if (iterator != staticEntries_.end()) {
                iterator->second.lastUsedFrame = frameCounter_;
                static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(iterator->second, chunk));
                advanceStaticChunkTransitionAndAccounting(key, iterator->second, displayTimeEnabled_,
                                                          currentDisplayTimeSeconds_, totalStaticEstimatedBytes_,
                                                          activeTransitionKeys_, lastFrameTransitionUpdatedCount_);
                resolvedEntriesOut.push_back(&iterator->second);
            }
        }
    } else {
        for (std::size_t index = 0U; index < staticChunks.size(); ++index) {
            CachedSurfaceChunkGeometry* entry = warmResolvedEntries[index];
            if (entry != nullptr) {
                entry->lastUsedFrame = frameCounter_;
                static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(*entry, staticChunks[index]));
                if (entry->transitionActive) {
                    advanceStaticChunkTransitionAndAccounting(makeSurfaceChunkCacheKey(staticChunks[index]), *entry,
                                                              displayTimeEnabled_, currentDisplayTimeSeconds_,
                                                              totalStaticEstimatedBytes_, activeTransitionKeys_,
                                                              lastFrameTransitionUpdatedCount_);
                }
                resolvedEntriesOut.push_back(entry);
            }
        }
    }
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
    bool& dynamicGeometryChangedOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, &relief);
    synchronizeLiveBolideCraters(explorer, radiusMeters, &relief);
    synchronizeLiveSeismicEdits(explorer, radiusMeters, &relief);
    staticFallbackChunksOut.clear();
    resolvedDynamicEntriesOut.clear();
    remeshedDynamicCountOut = 0U;
    dynamicGeometryChangedOut = false;

    const DynamicFlowAnchorIdentity anchorIdentity = makeDynamicFlowAnchorIdentity(localFlow);
    const bool fluidOrAmbientWindowChanged = !hasFlowAnchorIdentity_ || lastFlowFluidKind_ != localFlow.fluidKind ||
                                             lastFlowAmbientSolidusKelvin_ != localFlow.ambientSkinSolidusKelvin ||
                                             lastFlowAmbientLiquidusKelvin_ != localFlow.ambientSkinLiquidusKelvin ||
                                             lastFlowAmbientPercolation_ != localFlow.ambientSkinPercolationThreshold;
    if (fluidOrAmbientWindowChanged || !(anchorIdentity == flowAnchorIdentity_)) {
        if (fluidOrAmbientWindowChanged) {
            dynamicBases_.clear();
        }
        dynamicBakedEntries_.clear();
        lastDynamicKeys_.clear();
        flowAnchorIdentity_ = anchorIdentity;
        hasFlowAnchorIdentity_ = true;
        lastFlowFluidKind_ = localFlow.fluidKind;
        lastFlowAmbientSolidusKelvin_ = localFlow.ambientSkinSolidusKelvin;
        lastFlowAmbientLiquidusKelvin_ = localFlow.ambientSkinLiquidusKelvin;
        lastFlowAmbientPercolation_ = localFlow.ambientSkinPercolationThreshold;
        ++flowAnchorGeneration_;
        hasDynamicBaked_ = false;
        lastDynamicPatchRevision_ = 0U;
    }

    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
            ? &*relief.planetaryCells
            : nullptr;
    populateMissingDynamicSurfaceChunkBases(dynamicCandidates, dynamicBases_, dynamicBakedEntries_, frameCounter_,
                                            flowAnchorGeneration_, explorer, radiusMeters, relief, planetary, localFlow,
                                            workQueue);

    std::vector<SurfaceChunkCacheKey> activeKeys;
    std::vector<glm::vec4> activeChunks;
    std::vector<const CachedDynamicChunkBase*> activeBases;
    partitionDynamicChunkCandidates(dynamicCandidates, planetary, frameCounter_, dynamicBases_, dynamicBakedEntries_,
                                    staticFallbackChunksOut, activeKeys, activeChunks, activeBases);

    std::vector<std::size_t> missingIndices;
    std::vector<bool> missingActiveFluidFlags;
    collectStaleDynamicChunkBakeIndices(activeKeys, activeBases, dynamicBakedEntries_, localFlow, frameCounter_,
                                        hasDynamicBaked_, lastDynamicPatchRevision_, missingIndices,
                                        missingActiveFluidFlags);
    if (!missingIndices.empty()) {
        std::vector<CachedSurfaceChunkGeometry> builtChunks(missingIndices.size());
        runParallelChunkRange(missingIndices.size(), workQueue, [&](std::size_t missingSlot) {
            const std::size_t activeIndex = missingIndices[missingSlot];
            bakeDynamicFlowChunkFromBase(builtChunks[missingSlot], *activeBases[activeIndex], relief, planetary,
                                         localFlow, explorer, radiusMeters, missingActiveFluidFlags[missingSlot]);
        });
        dynamicBakedEntries_.reserve(dynamicBakedEntries_.size() + missingIndices.size());
        for (std::size_t missingSlot = 0U; missingSlot < missingIndices.size(); ++missingSlot) {
            const std::size_t activeIndex = missingIndices[missingSlot];
            builtChunks[missingSlot].lastUsedFrame = frameCounter_;
            builtChunks[missingSlot].geometryRevision = allocateNextSurfaceChunkGeometryRevision();
            builtChunks[missingSlot].bakedPatchRevision = localFlow.patchRevision;
            builtChunks[missingSlot].bakedWithActiveMobileFluid = missingActiveFluidFlags[missingSlot];
            dynamicBakedEntries_.insert_or_assign(activeKeys[activeIndex], std::move(builtChunks[missingSlot]));
        }
        evictDynamicBakedSurfaceChunkEntriesIfNeeded(dynamicBakedEntries_, frameCounter_);
    }
    const bool anyDynamicHeaderUpdated =
        resolveSynchronizedDynamicEntries(activeKeys, activeChunks, dynamicBakedEntries_, resolvedDynamicEntriesOut);
    remeshedDynamicCountOut = missingIndices.size();
    dynamicGeometryChangedOut = !hasDynamicBaked_ || lastDynamicPatchRevision_ != localFlow.patchRevision ||
                                !missingIndices.empty() || anyDynamicHeaderUpdated || lastDynamicKeys_ != activeKeys;
    lastDynamicPatchRevision_ = localFlow.patchRevision;
    lastDynamicKeys_ = std::move(activeKeys);
    hasDynamicBaked_ = true;
}

} // namespace derivean::render::world
