#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AdvanceSurfaceChunkMorphTransitions.hpp"
#include "surface-chunk-cache/fn/BakeMissingStaticSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"
#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"
#include "surface-chunk-cache/fn/PopulateMissingDynamicChunkBases.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <utility>

namespace derivean::render::world {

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
    synchronizeLiveBolideOverlayCache(staticEntries_, activeTransitionKeys_, dynamicBases_, lastDynamicKeys_,
                                      totalStaticEstimatedBytes_, hasDynamicBaked_, cacheEpoch_,
                                      lastLiveBolideLedgerRevision_, lastLiveBolideThermalRevision_, explorer,
                                      radiusMeters, relief);
}

void SurfaceChunkGeometryCache::synchronizeLiveSeismicEdits(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    synchronizeLiveSeismicOverlayCache(staticEntries_, activeTransitionKeys_, dynamicBases_, lastDynamicKeys_,
                                       totalStaticEstimatedBytes_, hasDynamicBaked_, cacheEpoch_,
                                       lastLiveSeismicLedgerRevision_, lastLiveSeismicThermalRevision_, explorer,
                                       radiusMeters, relief);
}

void SurfaceChunkGeometryCache::commitRebuiltStaticChunks(std::span<const glm::vec4> missingChunks,
                                                          std::span<const SurfaceChunkCacheKey> missingKeys,
                                                          std::vector<CachedSurfaceChunkGeometry>& builtChunks,
                                                          const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                          double radiusMeters) {
    commitRebuiltStaticChunksWithMorphTransitions(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                                  lastFrameTransitionUpdatedCount_, frameCounter_, displayTimeEnabled_,
                                                  currentDisplayTimeSeconds_, missingChunks, missingKeys, builtChunks,
                                                  explorer, radiusMeters);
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

    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    collectMissingAndStaleStaticSurfaceChunks(staticChunks, staticEntries_, magmaCrustContext, missingChunks,
                                              missingKeys);

    if (!missingChunks.empty()) {
        remeshedCountOut = missingChunks.size();
        std::vector<CachedSurfaceChunkGeometry> builtChunks;
        bakeMissingStaticSurfaceChunks(missingChunks, missingKeys, explorer, radiusMeters, relief, planetary,
                                       uniformPlanet, hasLiveBolideCraters, hasLiveSeismicEdits, workQueue,
                                       builtChunks);
        commitRebuiltStaticChunks(missingChunks, missingKeys, builtChunks, explorer, radiusMeters);
        evictStaticEntriesIfNeeded();
    }

    for (const glm::vec4 chunk : staticChunks) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = staticEntries_.find(key);
        if (iterator != staticEntries_.end()) {
            iterator->second.lastUsedFrame = frameCounter_;
            advanceStaticChunkTransitionAndAccounting(key, iterator->second, displayTimeEnabled_,
                                                      currentDisplayTimeSeconds_, totalStaticEstimatedBytes_,
                                                      activeTransitionKeys_, lastFrameTransitionUpdatedCount_);
            resolvedEntriesOut.push_back(&iterator->second);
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

    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
            ? &*relief.planetaryCells
            : nullptr;
    populateMissingDynamicSurfaceChunkBases(dynamicCandidates, dynamicBases_, frameCounter_, explorer, radiusMeters,
                                            relief, planetary, localFlow, workQueue);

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
    evictStaticSurfaceChunkEntriesIfNeeded(staticEntries_, activeTransitionKeys_, totalStaticEstimatedBytes_,
                                           frameCounter_);
}

void SurfaceChunkGeometryCache::evictDynamicBasesIfNeeded() {
    evictDynamicSurfaceChunkBasesIfNeeded(dynamicBases_, frameCounter_);
}

} // namespace derivean::render::world
