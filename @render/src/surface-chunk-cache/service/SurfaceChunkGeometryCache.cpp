// Cohesive static & dynamic surface chunk LRU geometry cache (~315 lines): owns identity synchronization,
// atomic cascade-version tile-footprint invalidation, dynamic flow base caching, and memory-bounded LRU eviction.
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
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
    dynamicBases_.clear();
    lastDynamicKeys_.clear();
    totalStaticEstimatedBytes_ = 0U;
    hasBaseIdentity_ = false;
    hasFlowAnchorIdentity_ = false;
    hasDynamicBaked_ = false;
    lastDynamicPatchRevision_ = 0U;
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

void SurfaceChunkGeometryCache::resolveStaticChunks(std::span<const glm::vec4> staticChunks,
                                                    const SurfaceExplorer& explorer, double radiusMeters,
                                                    const SurfaceRelief* relief, core::WorkQueue* workQueue,
                                                    std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut,
                                                    std::size_t& remeshedCountOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, relief);
    resolvedEntriesOut.clear();
    resolvedEntriesOut.reserve(staticChunks.size());

    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;
    const bool usesRegionalCascade = planetaryUsesRegionalCascade(planetary);
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    const bool uniformPlanet = planetary == nullptr || (planetary->isUniformElevation &&
                                                        planetary->isUniformTemperature && planetary->isUniformAlbedo);
    remeshedCountOut = 0U;

    constexpr std::size_t maximumConsistencyPasses = 4U;
    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    for (std::size_t passIndex = 0U; passIndex < maximumConsistencyPasses; ++passIndex) {
        const std::uint64_t snapshotCascadeVersion =
            usesRegionalCascade ? planetary->regionalCascadeCache->cacheVersion() : 0U;
        missingChunks.clear();
        missingKeys.clear();
        for (const glm::vec4 chunk : staticChunks) {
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
                runParallelChunkRange(missingChunks.size(), workQueue, [&](std::size_t index) {
                    const std::uint64_t chunkStartVersion =
                        usesRegionalCascade ? planetary->regionalCascadeCache->cacheVersion() : 0U;
                    const SurfaceChunkSampling sampling = planSurfaceChunkSampling(
                        missingChunks[index], *relief, *planetary, explorer, radiusMeters, true);
                    bakePlanetarySurfaceChunk(builtChunks[index], sampling, *relief, *planetary, explorer, radiusMeters,
                                              true);
                    if (usesRegionalCascade) {
                        const std::uint64_t chunkEndVersion = planetary->regionalCascadeCache->cacheVersion();
                        const bool cleanBake =
                            !highSpeedFlight || (chunkStartVersion == chunkEndVersion &&
                                                 !builtChunks[index].observedInconsistentCascadeDuringBake);
                        builtChunks[index].bakedCascadeVersion = cleanBake ? chunkEndVersion : 0U;
                    }
                });

                if (usesRegionalCascade && highSpeedFlight &&
                    planetary->regionalCascadeCache->cacheVersion() == snapshotCascadeVersion) {
                    const auto sourceView = makeRegionalCrustSourceView(*planetary);
                    for (std::size_t index = 0U; index < builtChunks.size(); ++index) {
                        auto& built = builtChunks[index];
                        if (built.touchedCascadeTileKeys.empty()) {
                            continue;
                        }
                        bool anyMissingTile = false;
                        const std::uint64_t mainThreadPresenceHash = computeLiveRegionalCascadePresenceHash(
                            *planetary->regionalCascadeCache, sourceView, built.touchedCascadeTileKeys, anyMissingTile);
                        if (built.bakedCascadeVersion == 0U ||
                            built.bakedCascadePresenceHash != mainThreadPresenceHash) {
                            const SurfaceChunkSampling sampling = planSurfaceChunkSampling(
                                missingChunks[index], *relief, *planetary, explorer, radiusMeters, true);
                            bakePlanetarySurfaceChunk(built, sampling, *relief, *planetary, explorer, radiusMeters,
                                                      true);
                            built.bakedCascadeVersion =
                                (planetary->regionalCascadeCache->cacheVersion() == snapshotCascadeVersion &&
                                 !built.observedInconsistentCascadeDuringBake)
                                    ? snapshotCascadeVersion
                                    : 0U;
                        }
                    }
                }
            }

            const std::uint64_t afterBakeVersion =
                usesRegionalCascade ? planetary->regionalCascadeCache->cacheVersion() : 0U;
            staticEntries_.reserve(staticEntries_.size() + missingChunks.size());
            for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
                builtChunks[index].lastUsedFrame = frameCounter_;
                if (usesRegionalCascade && !highSpeedFlight) {
                    builtChunks[index].bakedCascadeVersion = afterBakeVersion;
                }
                auto existing = staticEntries_.find(missingKeys[index]);
                if (existing != staticEntries_.end()) {
                    totalStaticEstimatedBytes_ -= std::min(totalStaticEstimatedBytes_, existing->second.estimatedBytes);
                    existing->second = std::move(builtChunks[index]);
                    totalStaticEstimatedBytes_ += existing->second.estimatedBytes;
                } else {
                    const auto [iterator, inserted] =
                        staticEntries_.emplace(missingKeys[index], std::move(builtChunks[index]));
                    if (inserted) {
                        totalStaticEstimatedBytes_ += iterator->second.estimatedBytes;
                    }
                }
            }
            evictStaticEntriesIfNeeded();
        }

        if (!usesRegionalCascade || !highSpeedFlight ||
            planetary->regionalCascadeCache->cacheVersion() == snapshotCascadeVersion) {
            break;
        }
    }

    for (const glm::vec4 chunk : staticChunks) {
        auto iterator = staticEntries_.find(makeSurfaceChunkCacheKey(chunk));
        if (iterator != staticEntries_.end()) {
            iterator->second.lastUsedFrame = frameCounter_;
            resolvedEntriesOut.push_back(&iterator->second);
        }
    }
}

void SurfaceChunkGeometryCache::resolveDynamicChunks(
    std::span<const glm::vec4> dynamicCandidates, const SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceRelief& relief, const LocalSurfaceFlowSnapshot& localFlow, core::WorkQueue* workQueue,
    std::vector<glm::vec4>& staticFallbackChunksOut, std::vector<CachedSurfaceChunkGeometry>& dynamicBakedStorage,
    std::vector<const CachedSurfaceChunkGeometry*>& resolvedDynamicEntriesOut, std::size_t& remeshedDynamicCountOut,
    bool& dynamicGeometryChangedOut) {
    synchronizeBaseIdentity(explorer, radiusMeters, &relief);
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
        std::vector<CachedDynamicChunkBase> builtBases(missingChunks.size());
        runParallelChunkRange(missingChunks.size(), workQueue, [&](std::size_t index) {
            buildDynamicChunkBase(builtBases[index], missingChunks[index], relief, planetary, localFlow, explorer,
                                  radiusMeters);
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
