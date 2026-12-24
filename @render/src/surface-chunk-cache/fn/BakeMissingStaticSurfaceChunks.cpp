#include "surface-chunk-cache/fn/BakeMissingStaticSurfaceChunks.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::render::world {

void collectMissingAndStaleStaticSurfaceChunks(
    std::span<const glm::vec4> staticChunks,
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    const ChunkMagmaCrustContext& magmaCrustContext, std::vector<glm::vec4>& missingChunksOut,
    std::vector<SurfaceChunkCacheKey>& missingKeysOut, std::vector<CachedSurfaceChunkGeometry*>* resolvedEntriesOut,
    bool highSpeedFlight) {
    constexpr std::size_t maximumStaggeredMagmaCrustRefreshesPerFrame = 24U;
    if (resolvedEntriesOut != nullptr) {
        resolvedEntriesOut->assign(staticChunks.size(), nullptr);
    }
    std::vector<std::size_t> staleMagmaChunkIndices;
    for (std::size_t chunkIndex = 0U; chunkIndex < staticChunks.size(); ++chunkIndex) {
        const glm::vec4 chunk = staticChunks[chunkIndex];
        const SurfaceChunkCacheKey key = makeSurfaceChunkCacheKey(chunk);
        auto iterator = staticEntries.find(key);
        const bool staleHighSpeedMode =
            iterator != staticEntries.end() && ((!highSpeedFlight && iterator->second.bakedAsHighSpeedHeightfield) ||
                                                (highSpeedFlight && chunk.z < continuousHeightfieldMinimumChunkMeters &&
                                                 iterator->second.roofKind != SurfaceChunkRoofKind::Heightfield));
        if (iterator == staticEntries.end() || staleHighSpeedMode) {
            missingChunksOut.push_back(chunk);
            missingKeysOut.push_back(key);
        } else {
            if (resolvedEntriesOut != nullptr) {
                (*resolvedEntriesOut)[chunkIndex] = &iterator->second;
            }
            if (magmaCrustContext.enabled && iterator->second.bakedWithMagmaCrust &&
                iterator->second.bakedMagmaCrustEpoch !=
                    computeStaticChunkMagmaCrustEpoch(chunk.z, magmaCrustContext.elapsedSeconds)) {
                staleMagmaChunkIndices.push_back(chunkIndex);
            }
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
            missingChunksOut.push_back(chunk);
            missingKeysOut.push_back(makeSurfaceChunkCacheKey(chunk));
        }
    }
}

void bakeMissingStaticSurfaceChunks(std::span<const glm::vec4> missingChunks,
                                    std::span<const SurfaceChunkCacheKey> missingKeys,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                    bool uniformPlanet, bool hasLiveBolideCraters, bool hasLiveSeismicEdits,
                                    core::WorkQueue* workQueue,
                                    std::vector<CachedSurfaceChunkGeometry>& builtChunksOut) {
    builtChunksOut.resize(missingChunks.size());
    if (uniformPlanet) {
        const glm::vec3 uniformAlbedo = planetary != nullptr
                                            ? engine::surfaceExplorer::readPlanetaryCellMatteAlbedoRgb(*planetary, 0U)
                                            : engine::surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
        const SampledSurfaceCell uniformCell{
            .column = planetary != nullptr ? planetary->cellColumns.front()
                      : relief != nullptr  ? relief->reference
                                           : engine::surfaceExplorer::SurfaceVoxelColumn{},
            .surfaceTemperatureKelvin =
                planetary != nullptr ? engine::surfaceExplorer::readPlanetaryCellTemperatureKelvin(*planetary, 0U)
                                     : 0.0f,
            .matteAlbedoRgb = uniformAlbedo,
            .packedMatteAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(uniformAlbedo, computeUniformPlanetaryLiquidWaterFraction(planetary),
                                                  computeUniformPlanetaryContinuousWaterMeshFlag(planetary)),
        };
        for (std::size_t index = 0U; index < missingChunks.size(); ++index) {
            bakeUniformSurfaceChunk(builtChunksOut[index], missingChunks[index], uniformCell);
        }
        return;
    }

    // Schedule coarsest (slowest) chunks first (LPT) with 1-chunk dynamic work-stealing so slow coarse chunks never
    // clump into one thread's 16-item claim, while writing each output to its deterministic chunkIndex slot.
    std::vector<std::size_t> scheduledIndices(missingChunks.size());
    for (std::size_t slot = 0U; slot < missingChunks.size(); ++slot) {
        scheduledIndices[slot] = slot;
    }
    if (missingChunks.size() >= 8U) {
        std::ranges::sort(scheduledIndices, [&](std::size_t firstIndex, std::size_t secondIndex) noexcept {
            return missingChunks[firstIndex].z > missingChunks[secondIndex].z;
        });
    }
    const bool skipPlanForSupersonicFineChunks = canUseHighSpeedFineHeightfield(explorer, relief, planetary);
    const auto bakeScheduledSlot = [&](std::size_t slot, std::uint32_t& workerHintTriangleIndex) {
        const std::size_t chunkIndex = scheduledIndices[slot];
        const glm::vec4 chunk = missingChunks[chunkIndex];
        const SurfaceChunkSampling sampling =
            (chunk.z >= continuousHeightfieldMinimumChunkMeters || skipPlanForSupersonicFineChunks)
                ? SurfaceChunkSampling{chunk, workerHintTriangleIndex, std::nullopt}
                : planSurfaceChunkSampling(chunk, *relief, *planetary, explorer, radiusMeters, true);
        if (sampling.hintTriangleIndex != engine::surfaceExplorer::invalidDelaunayTriangleHint) {
            workerHintTriangleIndex = sampling.hintTriangleIndex;
        }
        bakePlanetarySurfaceChunk(builtChunksOut[chunkIndex], sampling, *relief, *planetary, explorer, radiusMeters,
                                  true);
        tagBakedIncandescentLiveOverlays(builtChunksOut[chunkIndex].bakedWithIncandescentLiveBolide,
                                         builtChunksOut[chunkIndex].bakedWithIncandescentLiveSeismic,
                                         missingKeys[chunkIndex], *relief, explorer, radiusMeters, hasLiveBolideCraters,
                                         hasLiveSeismicEdits);
    };
    runDynamicWorkStealingWorkers(scheduledIndices.size(), workQueue, 4U, [&](const auto& claimNextSlot) {
        std::uint32_t workerHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        for (;;) {
            const std::size_t slot = claimNextSlot();
            if (slot >= scheduledIndices.size()) {
                return;
            }
            bakeScheduledSlot(slot, workerHint);
        }
    });
}

} // namespace derivean::render::world
