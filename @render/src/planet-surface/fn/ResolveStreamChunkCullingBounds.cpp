#include "planet-surface/fn/ResolveStreamChunkCullingBounds.hpp"

#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/RunParallelChunkRange.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <utility>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumCullingCacheEntries = 16'384U;
constexpr std::size_t cullingBoundsParallelBatchSize = 8U;

void computeChunkBoundingSphereForElevations(const engine::surfaceExplorer::SurfaceChunk& chunk,
                                             double planetRadiusMeters, double minimumElevationMeters,
                                             double maximumElevationMeters, glm::dvec3& boundingCenterMetersOut,
                                             double& boundingRadiusMetersOut) noexcept {
    std::array<glm::dvec2, 5U> chartPoints{};
    std::array<glm::dvec3, 5U> sampleDirections{};
    computeChunkChartSampleDirections(chunk, planetRadiusMeters, chartPoints, sampleDirections);
    computeChunkBoundingSphereForSamples(chartPoints, sampleDirections, planetRadiusMeters, minimumElevationMeters,
                                         maximumElevationMeters, boundingCenterMetersOut, boundingRadiusMetersOut);
}

void evictStaleCullingBounds(SurfaceChunkCullingCache& cache) {
    if (cache.entries.size() <= maximumCullingCacheEntries) {
        return;
    }
    const std::size_t targetEntries = (maximumCullingCacheEntries * 3U) / 4U;
    evictLeastRecentlyUsedEntries(
        cache.entries, cache.frameCounter,
        [&]() noexcept {
            return cache.entries.size() <= targetEntries;
        },
        [](const SurfaceChunkCullingBounds&) noexcept {
        });
}

} // namespace

void resolveStreamChunkCullingBounds(std::span<const engine::surfaceExplorer::SurfaceChunk> streamChunks,
                                     double planetRadiusMeters, double staticGlobalMinimumElevation,
                                     double staticGlobalMaximumElevation,
                                     const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                     const engine::surfaceExplorer::SurfaceExplorer* explorer,
                                     SurfaceChunkCullingCache* cullingCache, core::WorkQueue* workQueue,
                                     std::vector<SurfaceChunkCullingBounds>& resolvedBoundsOut) {
    const std::size_t chunkCount = streamChunks.size();
    resolvedBoundsOut.resize(chunkCount);

    std::vector<std::size_t> missingIndices;
    missingIndices.reserve(chunkCount);
    const bool useCullingCache = cullingCache != nullptr && explorer != nullptr;
    if (useCullingCache) {
        const double displayTimeSeconds = cullingCache->displayTimeSeconds;
        for (std::size_t index = 0U; index < chunkCount; ++index) {
            const auto& chunk = streamChunks[index];
            const SurfaceChunkBoundsKey key{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
            auto iterator = cullingCache->entries.find(key);
            if (iterator != cullingCache->entries.end()) {
                if (iterator->second.hasActiveElevationUnion &&
                    (displayTimeSeconds < 0.0 ||
                     displayTimeSeconds >= iterator->second.unionExpiryDisplayTimeSeconds)) {
                    iterator->second.minimumElevationMeters = iterator->second.targetMinimumElevationMeters;
                    iterator->second.maximumElevationMeters = iterator->second.targetMaximumElevationMeters;
                    iterator->second.unionExpiryDisplayTimeSeconds = 0.0;
                    iterator->second.hasActiveElevationUnion = false;
                    computeChunkBoundingSphereForElevations(
                        chunk, planetRadiusMeters, iterator->second.minimumElevationMeters,
                        iterator->second.maximumElevationMeters, iterator->second.boundingCenterMeters,
                        iterator->second.boundingRadiusMeters);
                }
                iterator->second.lastUsedFrame = cullingCache->frameCounter;
                resolvedBoundsOut[index] = iterator->second;
            } else {
                missingIndices.push_back(index);
            }
        }
    } else {
        for (std::size_t index = 0U; index < chunkCount; ++index) {
            missingIndices.push_back(index);
        }
    }

    const std::size_t missingCount = missingIndices.size();
    if (missingCount == 0U) {
        return;
    }

    const std::size_t batchCount =
        (missingCount + cullingBoundsParallelBatchSize - 1U) / cullingBoundsParallelBatchSize;
    runDynamicWorkStealingWorkers(batchCount, workQueue, 2U, [&](const auto& claimNextBatch) {
        std::uint32_t localHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        for (;;) {
            const std::size_t batchIndex = claimNextBatch();
            if (batchIndex >= batchCount) {
                return;
            }
            const std::size_t begin = batchIndex * cullingBoundsParallelBatchSize;
            const std::size_t end = std::min(begin + cullingBoundsParallelBatchSize, missingCount);
            for (std::size_t slot = begin; slot < end; ++slot) {
                const std::size_t chunkIndex = missingIndices[slot];
                resolvedBoundsOut[chunkIndex] = computeChunkStaticCullingBounds(
                    streamChunks[chunkIndex], planetRadiusMeters, staticGlobalMinimumElevation,
                    staticGlobalMaximumElevation, planetary, explorer, localHint);
            }
        }
    });

    if (!useCullingCache) {
        return;
    }

    const double displayTimeSeconds = cullingCache->displayTimeSeconds;
    cullingCache->entries.reserve(cullingCache->entries.size() + missingCount);
    for (const std::size_t chunkIndex : missingIndices) {
        const auto& chunk = streamChunks[chunkIndex];
        const SurfaceChunkBoundsKey key{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
        auto bounds = resolvedBoundsOut[chunkIndex];
        bounds.lastUsedFrame = cullingCache->frameCounter;
        if (displayTimeSeconds >= 0.0) {
            const auto existing = cullingCache->entries.find(key);
            if (existing != cullingCache->entries.end()) {
                const bool previousUnionExpired = existing->second.hasActiveElevationUnion &&
                                                  displayTimeSeconds >= existing->second.unionExpiryDisplayTimeSeconds;
                const double previousMinimum = previousUnionExpired ? existing->second.targetMinimumElevationMeters
                                                                    : existing->second.minimumElevationMeters;
                const double previousMaximum = previousUnionExpired ? existing->second.targetMaximumElevationMeters
                                                                    : existing->second.maximumElevationMeters;
                const double unionMinimum = std::min(previousMinimum, bounds.targetMinimumElevationMeters);
                const double unionMaximum = std::max(previousMaximum, bounds.targetMaximumElevationMeters);
                if (unionMinimum < bounds.minimumElevationMeters || unionMaximum > bounds.maximumElevationMeters) {
                    bounds.previousMinimumElevationMeters = previousMinimum;
                    bounds.previousMaximumElevationMeters = previousMaximum;
                    bounds.minimumElevationMeters = unionMinimum;
                    bounds.maximumElevationMeters = unionMaximum;
                    bounds.unionExpiryDisplayTimeSeconds =
                        displayTimeSeconds + heightfieldTemporalTransitionDurationSeconds;
                    bounds.hasActiveElevationUnion = true;
                    computeChunkBoundingSphereForElevations(chunk, planetRadiusMeters, bounds.minimumElevationMeters,
                                                            bounds.maximumElevationMeters, bounds.boundingCenterMeters,
                                                            bounds.boundingRadiusMeters);
                }
            }
        }
        resolvedBoundsOut[chunkIndex] = bounds;
        cullingCache->entries.insert_or_assign(key, bounds);
    }
    evictStaleCullingBounds(*cullingCache);
}

} // namespace derivean::render::world
