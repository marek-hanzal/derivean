#include "surface-chunk-cache/fn/PopulateMissingDynamicChunkBases.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BuildDynamicWaterStaticBase.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"
#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace derivean::render::world {
using namespace engine::surfaceExplorer;

void populateMissingDynamicSurfaceChunkBases(std::span<const glm::vec4> dynamicCandidates,
                                             DynamicChunkBaseMap& dynamicBases,
                                             SurfaceChunkGeometryMap& dynamicBakedEntries, std::uint64_t frameCounter,
                                             std::uint64_t flowAnchorGeneration, const SurfaceExplorer& explorer,
                                             double radiusMeters, const SurfaceRelief& relief,
                                             const PlanetarySurfaceRelief* planetary,
                                             const LocalSurfaceFlowSnapshot& localFlow, core::WorkQueue* workQueue,
                                             std::size_t maximumNewBasesPerFrame) {
    std::vector<glm::vec4> missingChunks;
    std::vector<SurfaceChunkCacheKey> missingKeys;
    std::vector<CachedDynamicChunkBase*> staleAnchorBases;
    for (const glm::vec4 chunk : dynamicCandidates) {
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = dynamicBases.find(key);
        if (iterator == dynamicBases.end()) {
            missingChunks.push_back(chunk);
            missingKeys.push_back(key);
        } else {
            iterator->second.lastUsedFrame = frameCounter;
            if (iterator->second.isContinuousHeightfield && iterator->second.chunk.w != chunk.w) {
                iterator->second.chunk.w = chunk.w;
                if (iterator->second.staticWaterHeightfieldOpaquePass &&
                    iterator->second.staticWaterHeightfieldOpaquePass->valid) {
                    static_cast<void>(synchronizeCachedHeightfieldHeaderEdgeFlags(
                        iterator->second.staticWaterHeightfieldOpaquePass->opaqueGeometry, chunk));
                    if (planetary != nullptr && planetary->hasAuthoritativeSeaIce) {
                        std::array<bool, 4U> refreshedBorders{};
                        static_cast<void>(scanHeightfieldTemplatesForFloatingSeaIce(
                            iterator->second.continuousHeightfieldTemplates, refreshedBorders));
                        std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                        detectNeighborChunkSeaIceBorders(chunk, planetary, &explorer, radiusMeters, hintTriangleIndex,
                                                         refreshedBorders);
                        iterator->second.staticWaterHeightfieldOpaquePass->sideBordersCombinedSeaIce = refreshedBorders;
                    }
                }
            }
            if (iterator->second.projectedFlowAnchorGeneration != flowAnchorGeneration) {
                staleAnchorBases.push_back(&iterator->second);
            }
        }
    }
    if (!staleAnchorBases.empty()) {
        runParallelChunkRange(staleAnchorBases.size(), workQueue, [&](std::size_t index) {
            CachedDynamicChunkBase& entry = *staleAnchorBases[index];
            reprojectDynamicChunkBaseForFlowAnchor(entry, localFlow, explorer, radiusMeters);
            if (entry.isContinuousHeightfield && entry.hasAnyBlendedCell &&
                entry.continuousHeightfieldTemplates.empty() &&
                canCacheDynamicContinuousHeightfield(relief, planetary, localFlow, entry.chunk, explorer,
                                                     radiusMeters)) {
                buildDynamicContinuousHeightfieldBase(entry, entry.chunk, *planetary, localFlow, explorer,
                                                      radiusMeters);
            } else if (entry.hasAnyBlendedCell && !entry.checkedStaticWaterOpaquePass &&
                       localFlow.fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
                std::uint32_t hintTriangleIndex = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                if (entry.isContinuousHeightfield && planetary != nullptr) {
                    buildStaticWaterHeightfieldOpaquePassIfEligible(entry, entry.chunk, *planetary, localFlow, explorer,
                                                                    radiusMeters, hintTriangleIndex);
                } else if (!entry.isContinuousHeightfield) {
                    buildStaticWaterVoxelOpaquePassIfEligible(entry, relief, planetary, localFlow, explorer,
                                                              radiusMeters, hintTriangleIndex);
                }
            }
            entry.projectedFlowAnchorGeneration = flowAnchorGeneration;
        });
    }
    if (missingChunks.empty()) {
        return;
    }
    if (missingChunks.size() > maximumNewBasesPerFrame) {
        selectBudgetedMissingStaticChunks(missingChunks, missingKeys, explorer.chartMeters, maximumNewBasesPerFrame);
    }

    const bool hasLiveBolideCraters =
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get());
    const bool hasLiveSeismicEdits = engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
    std::vector<CachedDynamicChunkBase> builtBases(missingChunks.size());
    std::vector<std::size_t> scheduledIndices(missingChunks.size());
    for (std::size_t slot = 0U; slot < missingChunks.size(); ++slot) {
        scheduledIndices[slot] = slot;
    }
    if (missingChunks.size() >= 4U) {
        std::ranges::sort(scheduledIndices, [&](std::size_t firstIndex, std::size_t secondIndex) noexcept {
            return missingChunks[firstIndex].z < missingChunks[secondIndex].z;
        });
    }
    const auto buildSlot = [&](std::size_t slot) {
        const std::size_t index = scheduledIndices[slot];
        buildDynamicChunkBase(builtBases[index], missingChunks[index], relief, planetary, localFlow, explorer,
                              radiusMeters);
        builtBases[index].projectedFlowAnchorGeneration = flowAnchorGeneration;
        tagBakedIncandescentLiveOverlays(builtBases[index].bakedWithIncandescentLiveBolide,
                                         builtBases[index].bakedWithIncandescentLiveSeismic, missingKeys[index], relief,
                                         explorer, radiusMeters, hasLiveBolideCraters, hasLiveSeismicEdits);
    };
    runDynamicWorkStealingWorkers(scheduledIndices.size(), workQueue, 4U, [&](const auto& claimNextSlot) {
        for (;;) {
            const std::size_t slot = claimNextSlot();
            if (slot >= scheduledIndices.size()) {
                return;
            }
            buildSlot(slot);
        }
    });
    dynamicBases.reserve(dynamicBases.size() + missingChunks.size());
    for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
        builtBases[index].lastUsedFrame = frameCounter;
        dynamicBases.emplace(missingKeys[index], std::move(builtBases[index]));
    }
    evictDynamicSurfaceChunkBasesIfNeeded(dynamicBases, dynamicBakedEntries, frameCounter);
}

} // namespace derivean::render::world
