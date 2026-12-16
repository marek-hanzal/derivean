#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"

#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumCullingCacheEntries = 16'384U;
constexpr std::size_t cullingBoundsParallelBatchSize = 32U;
constexpr double overhangGapVerticalPaddingMeters = 24.0;

[[nodiscard]] glm::dvec3 chartRadialDirection(glm::dvec2 chartMeters, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{chartMeters.x / radiusMeters, 1.0, chartMeters.y / radiusMeters});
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

SurfaceChunkCullingBounds computeChunkStaticCullingBounds(
    const engine::surfaceExplorer::SurfaceChunk& chunk, double planetRadiusMeters, double globalMinimumElevation,
    double globalMaximumElevation, const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::SurfaceExplorer* explorer, std::uint32_t& triangleHint) noexcept {
    const double edge = static_cast<double>(chunk.edgeMeters);
    const double halfEdge = 0.5 * edge;
    const double west = static_cast<double>(chunk.westMeters);
    const double north = static_cast<double>(chunk.northMeters);
    const std::array<glm::dvec2, 5U> chartPoints{{
        {west + halfEdge, north + halfEdge},
        {west, north},
        {west + edge, north},
        {west, north + edge},
        {west + edge, north + edge},
    }};

    const glm::dvec3 centerDirection = chartRadialDirection(chartPoints[0], planetRadiusMeters);
    double chunkAngularRadius = 0.0;
    std::array<glm::dvec3, 5U> sampleDirections{};
    sampleDirections[0] = centerDirection;
    for (std::size_t sampleIndex = 1U; sampleIndex < chartPoints.size(); ++sampleIndex) {
        sampleDirections[sampleIndex] = chartRadialDirection(chartPoints[sampleIndex], planetRadiusMeters);
        chunkAngularRadius =
            std::max(chunkAngularRadius,
                     std::acos(std::clamp(glm::dot(centerDirection, sampleDirections[sampleIndex]), -1.0, 1.0)));
    }

    double chunkMinimumElevation = globalMinimumElevation;
    double chunkMaximumElevation = globalMaximumElevation;
    bool bakedWithNonBlockingFallback = false;
    if (explorer != nullptr && planetary != nullptr && chunk.edgeMeters < 65536) {
        double localMinimum = std::numeric_limits<double>::max();
        double localMaximum = std::numeric_limits<double>::lowest();
        const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(*explorer);
        bakedWithNonBlockingFallback =
            highSpeedFlight && !hasWarmRegionalCascadeForChunk(*planetary, *explorer, planetRadiusMeters, chunk);
        const auto sampleElevationAtChart = [&](glm::dvec2 chartPoint, const glm::dvec3& localDirection) noexcept {
            const glm::dvec3 worldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(*explorer, localDirection));
            const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
                .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = highSpeedFlight,
            };
            double sampledElevation = 0.0;
            static_cast<void>(engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
                *planetary, worldDirection, triangleHint, &sampledElevation, &cascadeOptions));
            localMinimum = std::min(localMinimum, sampledElevation);
            localMaximum = std::max(localMaximum, sampledElevation);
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
        const double gapPadding = planetary->hasSurfaceGaps ? overhangGapVerticalPaddingMeters : 0.0;
        const double interiorReliefPadding = hasRegionalRelief ? std::clamp(0.45 * edge, 48.0, 1'200.0) : 4.0;
        double verticalMargin = std::max(interiorReliefPadding, 0.25 * (localMaximum - localMinimum)) + gapPadding;
        if (bakedWithNonBlockingFallback) {
            verticalMargin = std::max(verticalMargin, 1'600.0);
        }
        chunkMinimumElevation = std::max(globalMinimumElevation, localMinimum - verticalMargin);
        chunkMaximumElevation = std::min(globalMaximumElevation, localMaximum + verticalMargin);
    }

    std::array<glm::dvec3, 10U> cornerPoints{};
    glm::dvec3 boundsMinimum{std::numeric_limits<double>::max()};
    glm::dvec3 boundsMaximum{std::numeric_limits<double>::lowest()};
    for (std::size_t sampleIndex = 0U; sampleIndex < chartPoints.size(); ++sampleIndex) {
        const glm::dvec3 basePoint =
            engine::surfaceExplorer::projectSurfaceChart(chartPoints[sampleIndex], planetRadiusMeters);
        const glm::dvec3 lowPoint = basePoint + sampleDirections[sampleIndex] * chunkMinimumElevation;
        const glm::dvec3 highPoint = basePoint + sampleDirections[sampleIndex] * chunkMaximumElevation;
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

    return SurfaceChunkCullingBounds{
        .centerDirectionUnit = centerDirection,
        .boundingCenterMeters = boxCenter,
        .chunkAngularRadiusRadians = chunkAngularRadius,
        .boundingRadiusMeters = std::sqrt(boundingRadiusSquared),
        .minimumElevationMeters = chunkMinimumElevation,
        .maximumElevationMeters = chunkMaximumElevation,
        .lastUsedFrame = 0U,
        .bakedWithNonBlockingFallback = bakedWithNonBlockingFallback,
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
    if (useCullingCache) {
        for (std::size_t index = 0U; index < chunkCount; ++index) {
            const auto& chunk = streamChunks[index];
            const SurfaceChunkBoundsKey key{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
            auto iterator = cullingCache->entries.find(key);
            const bool needsFallbackHeal =
                iterator != cullingCache->entries.end() && iterator->second.bakedWithNonBlockingFallback &&
                (!highSpeedFlight || (planetary != nullptr && hasWarmRegionalCascadeForChunk(
                                                                  *planetary, *explorer, planetRadiusMeters, chunk)));
            if (iterator != cullingCache->entries.end() && !needsFallbackHeal) {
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
            cullingCache->entries.reserve(cullingCache->entries.size() + missingCount);
            for (const std::size_t chunkIndex : missingIndices) {
                const auto& chunk = streamChunks[chunkIndex];
                auto bounds = resolvedBoundsOut[chunkIndex];
                bounds.lastUsedFrame = cullingCache->frameCounter;
                cullingCache->entries.insert_or_assign(
                    SurfaceChunkBoundsKey{chunk.westMeters, chunk.northMeters, chunk.edgeMeters}, bounds);
            }
            evictStaleCullingBounds(*cullingCache);
        }
    }
}

} // namespace derivean::render::world
