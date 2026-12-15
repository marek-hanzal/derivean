#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"

#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumCullingCacheEntries = 16'384U;

[[nodiscard]] glm::dvec3 chartRadialDirection(glm::dvec2 chartMeters, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{chartMeters.x / radiusMeters, 1.0, chartMeters.y / radiusMeters});
}

[[nodiscard]] SurfaceChunkCullingBounds computeChunkStaticBounds(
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
    if (explorer != nullptr && planetary != nullptr && !planetary->hasSurfaceGaps && chunk.edgeMeters < 65536) {
        double localMinimum = std::numeric_limits<double>::max();
        double localMaximum = std::numeric_limits<double>::lowest();
        for (const auto& direction : sampleDirections) {
            const glm::dvec3 worldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(*explorer, direction));
            double sampledElevation = 0.0;
            static_cast<void>(engine::surfaceExplorer::samplePlanetarySurfaceWithHint(*planetary, worldDirection,
                                                                                      triangleHint, &sampledElevation));
            localMinimum = std::min(localMinimum, sampledElevation);
            localMaximum = std::max(localMaximum, sampledElevation);
        }
        const double verticalMargin = std::max(4.0, 0.15 * (localMaximum - localMinimum));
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
    };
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

void selectVisibleSurfaceChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                const engine::surfaceExplorer::SurfaceExplorerView& view, double planetRadiusMeters,
                                double tangentOfHalfViewAngle, double aspectRatio, std::vector<glm::vec4>& visible,
                                const engine::surfaceExplorer::SurfaceRelief* relief,
                                const engine::surfaceExplorer::SurfaceExplorer* explorer,
                                SurfaceChunkCullingCache* cullingCache) {
    visible.clear();
    const double tangentHorizontal = tangentOfHalfViewAngle * aspectRatio;
    const double horizontalMarginScale = std::hypot(1.0, tangentHorizontal);
    const double verticalMarginScale = std::hypot(1.0, tangentOfHalfViewAngle);
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::dvec3 planetOffset{0.0, planetRadiusMeters, 0.0};
    const glm::dvec3 observerFromCenter = view.eyeMeters + planetOffset;
    const double observerRadius = glm::length(observerFromCenter);
    const glm::dvec3 observerDirection = observerFromCenter / observerRadius;

    double staticGlobalMinimumElevation = 0.0;
    double staticGlobalMaximumElevation = 0.0;
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary = nullptr;
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* localFlow = nullptr;
    if (relief != nullptr) {
        using engine::surfaceExplorer::surfaceVoxelColumnElevationMeters;
        using engine::surfaceExplorer::surfaceVoxelHeightMeters;
        staticGlobalMinimumElevation = staticGlobalMaximumElevation =
            surfaceVoxelColumnElevationMeters(relief->reference);
        if (engine::surfaceExplorer::hasSurfaceGap(relief->reference)) {
            staticGlobalMinimumElevation = relief->reference.floorLayer * surfaceVoxelHeightMeters;
        }
        if (relief->planetaryCells &&
            engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
            planetary = &*relief->planetaryCells;
            staticGlobalMinimumElevation =
                std::min(staticGlobalMinimumElevation, planetary->minimumTopLayer * surfaceVoxelHeightMeters);
            staticGlobalMaximumElevation =
                std::max(staticGlobalMaximumElevation, planetary->maximumTopLayer * surfaceVoxelHeightMeters);
        }
        if (relief->localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
            localFlow = relief->localFlow.get();
        }
    }
    const double globalMinimumElevation =
        localFlow != nullptr ? std::min(staticGlobalMinimumElevation, localFlow->minimumElevationMeters - 1.0)
                             : staticGlobalMinimumElevation;
    const double globalMaximumElevation =
        localFlow != nullptr ? std::max(staticGlobalMaximumElevation, localFlow->maximumElevationMeters + 1.0)
                             : staticGlobalMaximumElevation;

    const bool useCullingCache = cullingCache != nullptr && explorer != nullptr;
    if (useCullingCache) {
        const SurfaceChunkCacheIdentity currentIdentity =
            makeSurfaceChunkCacheIdentity(*explorer, planetRadiusMeters, relief);
        if (!cullingCache->hasIdentity || !(cullingCache->identity == currentIdentity)) {
            cullingCache->entries.clear();
            cullingCache->identity = currentIdentity;
            cullingCache->hasIdentity = true;
        }
        ++cullingCache->frameCounter;
    }

    const double occluderRadius = planetRadiusMeters + globalMinimumElevation;
    const double maximumSurfaceRadius = planetRadiusMeters + globalMaximumElevation;
    const double horizonAngle = std::acos(std::clamp(occluderRadius / observerRadius, -1.0, 1.0)) +
                                std::acos(std::clamp(occluderRadius / maximumSurfaceRadius, -1.0, 1.0)) + 0.015;
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    for (const auto& chunk : stream.chunks) {
        SurfaceChunkCullingBounds bounds{};
        if (useCullingCache) {
            const SurfaceChunkBoundsKey key{chunk.westMeters, chunk.northMeters, chunk.edgeMeters};
            auto iterator = cullingCache->entries.find(key);
            if (iterator != cullingCache->entries.end()) {
                iterator->second.lastUsedFrame = cullingCache->frameCounter;
                bounds = iterator->second;
            } else {
                bounds = computeChunkStaticBounds(chunk, planetRadiusMeters, staticGlobalMinimumElevation,
                                                  staticGlobalMaximumElevation, planetary, explorer, triangleHint);
                bounds.lastUsedFrame = cullingCache->frameCounter;
                cullingCache->entries.emplace(key, bounds);
            }
        } else {
            bounds = computeChunkStaticBounds(chunk, planetRadiusMeters, staticGlobalMinimumElevation,
                                              staticGlobalMaximumElevation, planetary, explorer, triangleHint);
        }

        const double centerAngle =
            std::acos(std::clamp(glm::dot(bounds.centerDirectionUnit, observerDirection), -1.0, 1.0));
        if (centerAngle - bounds.chunkAngularRadiusRadians > horizonAngle) {
            continue;
        }

        double effectiveBoundingRadius = bounds.boundingRadiusMeters;
        if (explorer != nullptr && localFlow != nullptr && chunk.edgeMeters < 65536) {
            const double west = static_cast<double>(chunk.westMeters);
            const double north = static_cast<double>(chunk.northMeters);
            const double edge = static_cast<double>(chunk.edgeMeters);
            if (engine::surfaceExplorer::chartBoundsOverlapLocalSurfaceFlow(
                    *localFlow, *explorer, planetRadiusMeters, {west, north}, {west + edge, north + edge})) {
                const double lowerExpansion =
                    std::max(0.0, bounds.minimumElevationMeters - (localFlow->minimumElevationMeters - 1.0));
                const double upperExpansion =
                    std::max(0.0, (localFlow->maximumElevationMeters + 1.0) - bounds.maximumElevationMeters);
                effectiveBoundingRadius += std::max(lowerExpansion, upperExpansion);
            }
        }

        const glm::dvec3 relative = bounds.boundingCenterMeters - view.eyeMeters;
        const double depth = glm::dot(relative, view.look);
        if (depth < -effectiveBoundingRadius ||
            std::abs(glm::dot(relative, view.right)) >
                depth * tangentHorizontal + effectiveBoundingRadius * horizontalMarginScale ||
            std::abs(glm::dot(relative, viewUp)) >
                depth * tangentOfHalfViewAngle + effectiveBoundingRadius * verticalMarginScale) {
            continue;
        }

        const unsigned encodedEdgeFlags =
            static_cast<unsigned>(chunk.coarseEdges) | (static_cast<unsigned>(chunk.fineEdges) << 4U);
        visible.emplace_back(static_cast<float>(chunk.westMeters), static_cast<float>(chunk.northMeters),
                             static_cast<float>(chunk.edgeMeters), static_cast<float>(encodedEdgeFlags));
    }

    if (useCullingCache) {
        evictStaleCullingBounds(*cullingCache);
    }
}

} // namespace derivean::render::world
