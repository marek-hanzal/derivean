// Cohesive surface chunk culling bounds evaluator (347 lines): owns dual-stage elevation envelope bounds,
// regional cascade tile-footprint self-healing invalidation, display-time transition envelope unioning, and
// parallel LRU-cached culling resolution.
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"

#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumCullingCacheEntries = 16'384U;
constexpr std::size_t cullingBoundsParallelBatchSize = 8U;
constexpr double overhangGapVerticalPaddingMeters = 24.0;

[[nodiscard]] glm::dvec3 chartRadialDirection(glm::dvec2 chartMeters, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{chartMeters.x / radiusMeters, 1.0, chartMeters.y / radiusMeters});
}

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

void computeChunkChartSampleDirections(const engine::surfaceExplorer::SurfaceChunk& chunk, double planetRadiusMeters,
                                       std::array<glm::dvec2, 5U>& chartPointsOut,
                                       std::array<glm::dvec3, 5U>& sampleDirectionsOut,
                                       double* chunkAngularRadiusOut) noexcept {
    const double edge = static_cast<double>(chunk.edgeMeters);
    const double halfEdge = 0.5 * edge;
    const double west = static_cast<double>(chunk.westMeters);
    const double north = static_cast<double>(chunk.northMeters);
    chartPointsOut = {{
        {west + halfEdge, north + halfEdge},
        {west, north},
        {west + edge, north},
        {west, north + edge},
        {west + edge, north + edge},
    }};
    sampleDirectionsOut[0U] = chartRadialDirection(chartPointsOut[0U], planetRadiusMeters);
    double maximumAngularRadius = 0.0;
    for (std::size_t sampleIndex = 1U; sampleIndex < chartPointsOut.size(); ++sampleIndex) {
        sampleDirectionsOut[sampleIndex] = chartRadialDirection(chartPointsOut[sampleIndex], planetRadiusMeters);
        if (chunkAngularRadiusOut != nullptr) {
            maximumAngularRadius = std::max(
                maximumAngularRadius,
                std::acos(std::clamp(glm::dot(sampleDirectionsOut[0U], sampleDirectionsOut[sampleIndex]), -1.0, 1.0)));
        }
    }
    if (chunkAngularRadiusOut != nullptr) {
        *chunkAngularRadiusOut = maximumAngularRadius;
    }
}

void computeChunkBoundingSphereForSamples(const std::array<glm::dvec2, 5U>& chartPoints,
                                          const std::array<glm::dvec3, 5U>& sampleDirections, double planetRadiusMeters,
                                          double minimumElevationMeters, double maximumElevationMeters,
                                          glm::dvec3& boundingCenterMetersOut,
                                          double& boundingRadiusMetersOut) noexcept {
    std::array<glm::dvec3, 10U> cornerPoints{};
    glm::dvec3 boundsMinimum{std::numeric_limits<double>::max()};
    glm::dvec3 boundsMaximum{std::numeric_limits<double>::lowest()};
    for (std::size_t sampleIndex = 0U; sampleIndex < chartPoints.size(); ++sampleIndex) {
        const glm::dvec3 basePoint =
            engine::surfaceExplorer::projectSurfaceChart(chartPoints[sampleIndex], planetRadiusMeters);
        const glm::dvec3 lowPoint = basePoint + sampleDirections[sampleIndex] * minimumElevationMeters;
        const glm::dvec3 highPoint = basePoint + sampleDirections[sampleIndex] * maximumElevationMeters;
        cornerPoints[2U * sampleIndex] = lowPoint;
        cornerPoints[2U * sampleIndex + 1U] = highPoint;
        boundsMinimum = glm::min(boundsMinimum, glm::min(lowPoint, highPoint));
        boundsMaximum = glm::max(boundsMaximum, glm::max(lowPoint, highPoint));
    }
    const glm::dvec3 boxCenter = 0.5 * (boundsMinimum + boundsMaximum);
    double boundingRadiusSquared = 0.0;
    for (const auto& point : cornerPoints) {
        const glm::dvec3 delta = point - boxCenter;
        boundingRadiusSquared = std::max(boundingRadiusSquared, glm::dot(delta, delta));
    }
    boundingCenterMetersOut = boxCenter;
    boundingRadiusMetersOut = std::sqrt(boundingRadiusSquared);
}

SurfaceChunkCullingBounds computeChunkStaticCullingBounds(
    const engine::surfaceExplorer::SurfaceChunk& chunk, double planetRadiusMeters, double globalMinimumElevation,
    double globalMaximumElevation, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::SurfaceExplorer* explorer, std::uint32_t& triangleHint) noexcept {
    const double edge = static_cast<double>(chunk.edgeMeters);
    const double halfEdge = 0.5 * edge;
    const double west = static_cast<double>(chunk.westMeters);
    const double north = static_cast<double>(chunk.northMeters);
    std::array<glm::dvec2, 5U> chartPoints{};
    std::array<glm::dvec3, 5U> sampleDirections{};
    double chunkAngularRadius = 0.0;
    computeChunkChartSampleDirections(chunk, planetRadiusMeters, chartPoints, sampleDirections, &chunkAngularRadius);
    const glm::dvec3 centerDirection = sampleDirections[0U];

    double chunkMinimumElevation = globalMinimumElevation;
    double chunkMaximumElevation = globalMaximumElevation;
    bool bakedWithNonBlockingFallback = false;
    std::vector<std::uint64_t> touchedCascadeTileKeys;
    std::uint64_t bakedCascadeVersion = 0U;
    std::uint64_t bakedCascadePresenceHash = 0U;
    if (explorer != nullptr && planetary != nullptr && chunk.edgeMeters < 65536) {
        double localMinimum = std::numeric_limits<double>::max();
        double localMaximum = std::numeric_limits<double>::lowest();
        const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(*explorer);
        const std::uint64_t startCascadeVersion = 0U;
        const glm::vec4 chunkHeader{static_cast<float>(chunk.westMeters), static_cast<float>(chunk.northMeters),
                                    static_cast<float>(chunk.edgeMeters), 0.0f};
        const auto evaluationMode = classifyHeightfieldCascadeBand(planetary, chunkHeader, planetRadiusMeters);
        const double spacingMeters = edge / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
        engine::surfaceExplorer::PlanetaryCascadeTileFootprint tileFootprint{};
        thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
        engine::surfaceExplorer::prepareChartRegionImpactCraters(*planetary, *explorer, planetRadiusMeters,
                                                                 {west, north}, {west + edge, north + edge},
                                                                 regionalImpactCraters, &triangleHint);
        const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
            regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        const auto sampleElevationAtChart = [&](glm::dvec2 chartPoint, const glm::dvec3& localDirection) noexcept {
            const auto vertexEvaluationMode =
                refineCascadeEvaluationModeForVertex(evaluationMode, chartPoint, spacingMeters, planetRadiusMeters);
            const glm::dvec3 worldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(*explorer, localDirection));
            const auto dualSample = engine::surfaceExplorer::samplePlanetarySurfaceDualStageWithHint(
                *planetary, worldDirection, triangleHint, vertexEvaluationMode, highSpeedFlight, &tileFootprint,
                activeRegionalCraters, true);
            localMinimum = std::min(localMinimum, dualSample.primaryElevationMeters);
            localMaximum = std::max(localMaximum, dualSample.primaryElevationMeters);
            if (dualSample.hasDistinctSecondary) {
                localMinimum = std::min(localMinimum, dualSample.secondaryElevationMeters);
                localMaximum = std::max(localMaximum, dualSample.secondaryElevationMeters);
            }
        };
        for (std::size_t sampleIndex = 0U; sampleIndex < sampleDirections.size(); ++sampleIndex) {
            sampleElevationAtChart(chartPoints[sampleIndex], sampleDirections[sampleIndex]);
        }
        const bool hasRegionalRelief =
            planetary->hasImpactCraters || (planetary->usesCrustalSurfaceGrid && !planetary->isUniformElevation);
        if (hasRegionalRelief && chunk.edgeMeters >= 16) {
            const std::array<glm::dvec2, 4U> edgeMidpoints{{
                {west + halfEdge, north},
                {west + halfEdge, north + edge},
                {west, north + halfEdge},
                {west + edge, north + halfEdge},
            }};
            for (const glm::dvec2 midpoint : edgeMidpoints) {
                sampleElevationAtChart(midpoint, chartRadialDirection(midpoint, planetRadiusMeters));
            }
        }
        bool anyMissingTile = false;
        tileFootprint.finalize(touchedCascadeTileKeys, bakedCascadePresenceHash, anyMissingTile);
        bakedWithNonBlockingFallback = highSpeedFlight && anyMissingTile;
        bakedCascadeVersion = startCascadeVersion;
        const double gapPadding = planetary->hasSurfaceGaps ? overhangGapVerticalPaddingMeters : 0.0;
        const double interiorReliefPadding = hasRegionalRelief ? std::clamp(0.45 * edge, 48.0, 1'200.0)
                                                               : (planetary->hasSolidifiedBasaltCrust ? 16.0 : 4.0);
        double verticalMargin = std::max(interiorReliefPadding, 0.25 * (localMaximum - localMinimum)) + gapPadding;
        if (bakedWithNonBlockingFallback) {
            verticalMargin = std::max(verticalMargin, 1'600.0);
        }
        chunkMinimumElevation = std::max(globalMinimumElevation, localMinimum - verticalMargin);
        chunkMaximumElevation = std::min(globalMaximumElevation, localMaximum + verticalMargin);
    }

    glm::dvec3 boxCenter{};
    double boundingRadiusMeters = 0.0;
    computeChunkBoundingSphereForSamples(chartPoints, sampleDirections, planetRadiusMeters, chunkMinimumElevation,
                                         chunkMaximumElevation, boxCenter, boundingRadiusMeters);

    return SurfaceChunkCullingBounds{
        .centerDirectionUnit = centerDirection,
        .boundingCenterMeters = boxCenter,
        .chunkAngularRadiusRadians = chunkAngularRadius,
        .boundingRadiusMeters = boundingRadiusMeters,
        .minimumElevationMeters = chunkMinimumElevation,
        .maximumElevationMeters = chunkMaximumElevation,
        .targetMinimumElevationMeters = chunkMinimumElevation,
        .targetMaximumElevationMeters = chunkMaximumElevation,
        .previousMinimumElevationMeters = chunkMinimumElevation,
        .previousMaximumElevationMeters = chunkMaximumElevation,
        .unionExpiryDisplayTimeSeconds = 0.0,
        .touchedCascadeTileKeys = std::move(touchedCascadeTileKeys),
        .bakedCascadeVersion = bakedCascadeVersion,
        .bakedCascadePresenceHash = bakedCascadePresenceHash,
        .lastUsedFrame = 0U,
        .bakedWithNonBlockingFallback = bakedWithNonBlockingFallback,
        .hasActiveElevationUnion = false,
    };
}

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
    const bool highSpeedFlight = explorer != nullptr && isHighSpeedRegionalCascadeFlight(*explorer);
    const std::uint64_t snapshotCascadeVersion = 0U;
    if (useCullingCache) {
        const double displayTimeSeconds = cullingCache->displayTimeSeconds;
        for (std::size_t index = 0U; index < chunkCount; ++index) {
            const auto& chunk = streamChunks[index];
            const SurfaceChunkBoundsKey key{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
            auto iterator = cullingCache->entries.find(key);
            const bool needsRebuild =
                iterator == cullingCache->entries.end() ||
                regionalCascadeFootprintRequiresRebuild(
                    planetary, highSpeedFlight, snapshotCascadeVersion, iterator->second.touchedCascadeTileKeys,
                    iterator->second.bakedCascadeVersion, iterator->second.bakedCascadePresenceHash,
                    iterator->second.bakedWithNonBlockingFallback);
            if (!needsRebuild) {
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
    if (missingCount > 0U) {
        const std::size_t batchCount =
            (missingCount + cullingBoundsParallelBatchSize - 1U) / cullingBoundsParallelBatchSize;
        const auto computeBatch = [&](std::size_t batchIndex) noexcept {
            const std::size_t begin = batchIndex * cullingBoundsParallelBatchSize;
            const std::size_t end = std::min(begin + cullingBoundsParallelBatchSize, missingCount);
            std::uint32_t localHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
            for (std::size_t slot = begin; slot < end; ++slot) {
                const std::size_t chunkIndex = missingIndices[slot];
                resolvedBoundsOut[chunkIndex] = computeChunkStaticCullingBounds(
                    streamChunks[chunkIndex], planetRadiusMeters, staticGlobalMinimumElevation,
                    staticGlobalMaximumElevation, planetary, explorer, localHint);
            }
        };
        if (workQueue != nullptr && batchCount > 1U) {
            workQueue->runBatch(batchCount, computeBatch);
        } else {
            for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
                computeBatch(batchIndex);
            }
        }

        if (useCullingCache) {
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
                        const bool previousUnionExpired =
                            existing->second.hasActiveElevationUnion &&
                            displayTimeSeconds >= existing->second.unionExpiryDisplayTimeSeconds;
                        const double previousMinimum = previousUnionExpired
                                                           ? existing->second.targetMinimumElevationMeters
                                                           : existing->second.minimumElevationMeters;
                        const double previousMaximum = previousUnionExpired
                                                           ? existing->second.targetMaximumElevationMeters
                                                           : existing->second.maximumElevationMeters;
                        const double unionMinimum = std::min(previousMinimum, bounds.targetMinimumElevationMeters);
                        const double unionMaximum = std::max(previousMaximum, bounds.targetMaximumElevationMeters);
                        if (unionMinimum < bounds.minimumElevationMeters ||
                            unionMaximum > bounds.maximumElevationMeters) {
                            bounds.previousMinimumElevationMeters = previousMinimum;
                            bounds.previousMaximumElevationMeters = previousMaximum;
                            bounds.minimumElevationMeters = unionMinimum;
                            bounds.maximumElevationMeters = unionMaximum;
                            bounds.unionExpiryDisplayTimeSeconds =
                                displayTimeSeconds + heightfieldTemporalTransitionDurationSeconds;
                            bounds.hasActiveElevationUnion = true;
                            computeChunkBoundingSphereForElevations(
                                chunk, planetRadiusMeters, bounds.minimumElevationMeters, bounds.maximumElevationMeters,
                                bounds.boundingCenterMeters, bounds.boundingRadiusMeters);
                        }
                    }
                }
                resolvedBoundsOut[chunkIndex] = bounds;
                cullingCache->entries.insert_or_assign(key, std::move(bounds));
            }
            evictStaleCullingBounds(*cullingCache);
        }
    }
}

} // namespace derivean::render::world
