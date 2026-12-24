#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AdvanceSurfaceChunkMorphTransitions.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <chrono>
#include <cstddef>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::render::world {

struct ResolvedStaticSurfaceContext {
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary = nullptr;
    ChunkMagmaCrustContext magmaCrustContext{};
    bool hasLiveBolideCraters = false;
    bool hasLiveSeismicEdits = false;
    bool uniformPlanet = true;
};

[[nodiscard]] inline ResolvedStaticSurfaceContext resolveStaticSurfaceContext(
    const engine::surfaceExplorer::SurfaceRelief* relief, double radiusMeters) noexcept {
    ResolvedStaticSurfaceContext context{};
    context.planetary = relief != nullptr && relief->planetaryCells &&
                                engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
                            ? &*relief->planetaryCells
                            : nullptr;
    context.hasLiveBolideCraters =
        relief != nullptr && engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get());
    context.hasLiveSeismicEdits =
        relief != nullptr && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get());
    context.magmaCrustContext = relief != nullptr ? makeChunkMagmaCrustContext(*relief, context.planetary, radiusMeters)
                                                  : ChunkMagmaCrustContext{};
    const bool hasMoltenPlanetarySurface =
        context.magmaCrustContext.enabled &&
        planetaryHasAnyMoltenSurface(context.planetary, context.magmaCrustContext.solidusTemperatureKelvin);
    context.uniformPlanet =
        context.planetary == nullptr ||
        (!context.hasLiveBolideCraters && !context.hasLiveSeismicEdits && !hasMoltenPlanetarySurface &&
         context.planetary->isUniformElevation && context.planetary->isUniformTemperature &&
         context.planetary->isUniformAlbedo && context.planetary->isUniformOpticalProperties);
    return context;
}

template <typename BakeBatch>
inline void bakeMissingStaticChunksProgressively(std::span<const glm::vec4> missingChunks,
                                                 std::span<const SurfaceChunkCacheKey> missingKeys,
                                                 const SurfaceChunkGeometryMap& staticEntries,
                                                 const SurfaceChunkKeySet& deferredDynamicKeys,
                                                 glm::dvec2 observerChartMeters, std::size_t& remeshedCountInOut,
                                                 const BakeBatch& bakeAndCommitBatch) {
    const auto bakeStart = std::chrono::steady_clock::now();
    std::vector<glm::vec4> coarseCoverChunks;
    std::vector<SurfaceChunkCacheKey> coarseCoverKeys;
    collectMissingCoarseCoverChunks(missingChunks, staticEntries, coarseCoverChunks, coarseCoverKeys);
    bakeAndCommitBatch(coarseCoverChunks, coarseCoverKeys);
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - bakeStart).count();
    if (remeshedCountInOut >= staticProgressiveChunkBudgetPerFrame ||
        elapsedMilliseconds >= staticProgressiveWallBudgetMilliseconds) {
        return;
    }
    SurfaceChunkKeySet bakedCoarseKeys;
    bakedCoarseKeys.reserve(coarseCoverKeys.size());
    for (const SurfaceChunkCacheKey& coarseKey : coarseCoverKeys) {
        bakedCoarseKeys.insert(coarseKey);
    }
    std::vector<glm::vec4> remainingChunks;
    std::vector<SurfaceChunkCacheKey> remainingKeys;
    remainingChunks.reserve(missingChunks.size());
    remainingKeys.reserve(missingKeys.size());
    for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
        if (!bakedCoarseKeys.contains(missingKeys[index]) && !deferredDynamicKeys.contains(missingKeys[index])) {
            remainingChunks.push_back(missingChunks[index]);
            remainingKeys.push_back(missingKeys[index]);
        }
    }
    selectBudgetedMissingStaticChunks(remainingChunks, remainingKeys, observerChartMeters,
                                      staticProgressiveChunkBudgetPerFrame - remeshedCountInOut);
    bakeAndCommitBatch(remainingChunks, remainingKeys);
}

inline void emitWarmResolvedStaticSurfaceEntries(
    std::span<const glm::vec4> staticChunks, std::span<CachedSurfaceChunkGeometry* const> warmResolvedEntries,
    std::uint64_t frameCounter, bool displayTimeEnabled, double currentDisplayTimeSeconds,
    std::size_t& totalStaticEstimatedBytes, SurfaceChunkKeySet& activeTransitionKeys,
    std::size_t& lastFrameTransitionUpdatedCount, std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut) {
    for (std::size_t index = 0U; index < staticChunks.size(); ++index) {
        CachedSurfaceChunkGeometry* entry = warmResolvedEntries[index];
        if (entry == nullptr) {
            continue;
        }
        entry->lastUsedFrame = frameCounter;
        static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(*entry, staticChunks[index]));
        if (entry->transitionActive) {
            advanceStaticChunkTransitionAndAccounting(
                makeSurfaceChunkCacheKey(staticChunks[index]), *entry, displayTimeEnabled, currentDisplayTimeSeconds,
                totalStaticEstimatedBytes, activeTransitionKeys, lastFrameTransitionUpdatedCount);
        }
        resolvedEntriesOut.push_back(entry);
    }
}

template <typename BaseMap, typename GeometryMap>
inline void partitionDynamicChunkCandidates(
    std::span<const glm::vec4> dynamicCandidates, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    std::uint64_t frameCounter, BaseMap& dynamicBases, GeometryMap& dynamicBakedEntries,
    std::vector<glm::vec4>& staticFallbackChunksOut, std::vector<SurfaceChunkCacheKey>& activeKeysOut,
    std::vector<glm::vec4>& activeChunksOut, std::vector<const typename BaseMap::mapped_type*>& activeBasesOut,
    SurfaceChunkKeySet* deferredDynamicKeysOut = nullptr) {
    activeKeysOut.reserve(dynamicCandidates.size());
    activeChunksOut.reserve(dynamicCandidates.size());
    activeBasesOut.reserve(dynamicCandidates.size());
    for (const glm::vec4 chunk : dynamicCandidates) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = dynamicBases.find(key);
        if (iterator == dynamicBases.end()) {
            staticFallbackChunksOut.push_back(chunk);
            if (deferredDynamicKeysOut != nullptr) {
                deferredDynamicKeysOut->insert(key);
            }
            continue;
        }
        iterator->second.lastUsedFrame = frameCounter;
        iterator->second.chunk.w = chunk.w;
        if (iterator->second.staticWaterHeightfieldOpaquePass &&
            iterator->second.staticWaterHeightfieldOpaquePass->valid) {
            static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(
                iterator->second.staticWaterHeightfieldOpaquePass->opaqueGeometry, chunk));
        }
        if (!iterator->second.hasAnyBlendedCell) {
            staticFallbackChunksOut.push_back(chunk);
            continue;
        }
        if (auto bakedIterator = dynamicBakedEntries.find(key);
            bakedIterator != dynamicBakedEntries.end() &&
            heightfieldEdgeFlagsRequireClosureSkirtRebake(bakedIterator->second, chunk, planetary)) {
            dynamicBakedEntries.erase(bakedIterator);
        }
        activeKeysOut.push_back(key);
        activeChunksOut.push_back(chunk);
        activeBasesOut.push_back(&iterator->second);
    }
}

template <typename GeometryMap>
[[nodiscard]] inline bool resolveSynchronizedDynamicEntries(
    std::span<const SurfaceChunkCacheKey> activeKeys, std::span<const glm::vec4> activeChunks,
    GeometryMap& dynamicBakedEntries, std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut) {
    bool anyHeaderUpdated = false;
    resolvedEntriesOut.reserve(activeKeys.size());
    for (std::size_t activeIndex = 0U; activeIndex < activeKeys.size(); ++activeIndex) {
        auto& entry = dynamicBakedEntries.at(activeKeys[activeIndex]);
        anyHeaderUpdated =
            synchronizeCachedHeightfieldHeaderEdgeFlags(entry, activeChunks[activeIndex]) || anyHeaderUpdated;
        resolvedEntriesOut.push_back(&entry);
    }
    return anyHeaderUpdated;
}

inline void collectDecoupledDynamicStaticOpaqueEntries(
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    std::span<const CachedDynamicChunkBase* const> activeBases,
    std::vector<const CachedSurfaceChunkGeometry*>& resolvedStaticOpaqueEntriesOut) {
    resolvedStaticOpaqueEntriesOut.reserve(resolvedDynamicEntries.size());
    for (std::size_t activeIndex = 0U; activeIndex < resolvedDynamicEntries.size(); ++activeIndex) {
        if (!resolvedDynamicEntries[activeIndex]->omitOpaqueRoofPass) {
            continue;
        }
        const CachedDynamicChunkBase& base = *activeBases[activeIndex];
        if (base.staticWaterVoxelOpaquePass && base.staticWaterVoxelOpaquePass->valid) {
            resolvedStaticOpaqueEntriesOut.push_back(&base.staticWaterVoxelOpaquePass->opaqueGeometry);
        } else if (base.staticWaterHeightfieldOpaquePass && base.staticWaterHeightfieldOpaquePass->valid) {
            resolvedStaticOpaqueEntriesOut.push_back(&base.staticWaterHeightfieldOpaquePass->opaqueGeometry);
        }
    }
}

inline void collectStaticOpaqueEntriesWhenWaterPassSkipped(
    std::span<const glm::vec4> activeChunks, std::span<const CachedDynamicChunkBase* const> activeBases,
    std::vector<glm::vec4>& staticFallbackChunksOut,
    std::vector<const CachedSurfaceChunkGeometry*>* resolvedStaticOpaqueEntriesOut) {
    for (std::size_t activeIndex = 0U; activeIndex < activeBases.size(); ++activeIndex) {
        const CachedDynamicChunkBase& base = *activeBases[activeIndex];
        if (resolvedStaticOpaqueEntriesOut != nullptr && base.staticWaterVoxelOpaquePass &&
            base.staticWaterVoxelOpaquePass->valid) {
            resolvedStaticOpaqueEntriesOut->push_back(&base.staticWaterVoxelOpaquePass->opaqueGeometry);
        } else if (resolvedStaticOpaqueEntriesOut != nullptr && base.staticWaterHeightfieldOpaquePass &&
                   base.staticWaterHeightfieldOpaquePass->valid) {
            resolvedStaticOpaqueEntriesOut->push_back(&base.staticWaterHeightfieldOpaquePass->opaqueGeometry);
        } else {
            staticFallbackChunksOut.push_back(activeChunks[activeIndex]);
        }
    }
}

inline void synchronizeDynamicFlowAnchorState(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, DynamicChunkBaseMap& dynamicBases,
    SurfaceChunkGeometryMap& dynamicBakedEntries, std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
    DynamicFlowAnchorIdentity& flowAnchorIdentity, bool& hasFlowAnchorIdentity,
    engine::surfaceExplorer::SurfaceFlowFluidKind& lastFlowFluidKind, double& lastFlowAmbientSolidusKelvin,
    double& lastFlowAmbientLiquidusKelvin, double& lastFlowAmbientPercolation, std::uint64_t& flowAnchorGeneration,
    bool& hasDynamicBaked, std::uint64_t& lastDynamicPatchRevision) noexcept {
    const DynamicFlowAnchorIdentity anchorIdentity = makeDynamicFlowAnchorIdentity(localFlow);
    const bool fluidOrAmbientWindowChanged = !hasFlowAnchorIdentity || lastFlowFluidKind != localFlow.fluidKind ||
                                             lastFlowAmbientSolidusKelvin != localFlow.ambientSkinSolidusKelvin ||
                                             lastFlowAmbientLiquidusKelvin != localFlow.ambientSkinLiquidusKelvin ||
                                             lastFlowAmbientPercolation != localFlow.ambientSkinPercolationThreshold;
    if (!fluidOrAmbientWindowChanged && anchorIdentity == flowAnchorIdentity) {
        return;
    }
    if (fluidOrAmbientWindowChanged) {
        dynamicBases.clear();
    }
    dynamicBakedEntries.clear();
    lastDynamicKeys.clear();
    flowAnchorIdentity = anchorIdentity;
    hasFlowAnchorIdentity = true;
    lastFlowFluidKind = localFlow.fluidKind;
    lastFlowAmbientSolidusKelvin = localFlow.ambientSkinSolidusKelvin;
    lastFlowAmbientLiquidusKelvin = localFlow.ambientSkinLiquidusKelvin;
    lastFlowAmbientPercolation = localFlow.ambientSkinPercolationThreshold;
    ++flowAnchorGeneration;
    hasDynamicBaked = false;
    lastDynamicPatchRevision = 0U;
}

} // namespace derivean::render::world
