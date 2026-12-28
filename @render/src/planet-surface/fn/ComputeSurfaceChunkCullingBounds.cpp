#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"

#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PrepareRenderRegionImpactCraters.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::world {
namespace {

[[nodiscard]] glm::dvec3 chartRadialDirection(glm::dvec2 chartMeters, double radiusMeters) noexcept {
    return glm::normalize(glm::dvec3{chartMeters.x / radiusMeters, 1.0, chartMeters.y / radiusMeters});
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
    if (explorer != nullptr && planetary != nullptr && chunk.edgeMeters < 65536) {
        double localMinimum = std::numeric_limits<double>::max();
        double localMaximum = std::numeric_limits<double>::lowest();
        const bool hasActiveLandforms =
            planetary->processFields.valid && planetary->processFields.hasActiveMultiscaleLandforms;
        const bool hasRegionalRelief = planetary->hasImpactCraters || hasActiveLandforms;
        const std::size_t probeSampleCount = (hasRegionalRelief && chunk.edgeMeters >= 16) ? 9U : 5U;
        auto& regionalImpactCraters = engine::surfaceExplorer::acquireThreadLocalRegionalImpactCraterSet();
        prepareRenderChartRegionImpactCraters(*planetary, *explorer, planetRadiusMeters, {west, north},
                                              {west + edge, north + edge}, halfEdge, probeSampleCount,
                                              regionalImpactCraters, &triangleHint, nullptr);
        const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters =
            regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        bool allProbesSmoothMoltenOrAbyssal = !planetary->hasImpactCraters;
        const double spacingMeters = edge / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
        const double probeFilterWidthMeters =
            chunk.edgeMeters >= 256 ? std::max(spacingMeters, engine::regionalLandscape::mesoscaleFilterWidthEndMeters)
                                    : spacingMeters;
        const bool skippedMesoscaleForCulling = probeFilterWidthMeters > spacingMeters;
        const auto sampleElevationAtChart = [&](const glm::dvec3& localDirection) noexcept {
            const glm::dvec3 worldDirection =
                glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(*explorer, localDirection));
            double sampledElevationMeters = 0.0;
            const auto sample = engine::surfaceExplorer::samplePlanetarySurfaceWithHint(
                *planetary, worldDirection, triangleHint, &sampledElevationMeters, nullptr, activeRegionalCraters, true,
                nullptr, probeFilterWidthMeters);
            localMinimum = std::min(localMinimum, sampledElevationMeters);
            localMaximum = std::max(localMaximum, sampledElevationMeters);
            if (allProbesSmoothMoltenOrAbyssal) {
                const bool isMolten = sample.surfaceTemperatureKelvin >= 1100.0f || sample.liquidMassFraction >= 0.05f;
                const bool isDeepAbyssal = sample.oceanSurfaceDecomposition.hasWater &&
                                           sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters > 510.0;
                allProbesSmoothMoltenOrAbyssal = isMolten || isDeepAbyssal;
            }
        };
        for (std::size_t sampleIndex = 0U; sampleIndex < sampleDirections.size(); ++sampleIndex) {
            sampleElevationAtChart(sampleDirections[sampleIndex]);
        }
        if (hasRegionalRelief && chunk.edgeMeters >= 16) {
            const std::array<glm::dvec2, 4U> edgeMidpoints{{
                {west + halfEdge, north},
                {west + halfEdge, north + edge},
                {west, north + halfEdge},
                {west + edge, north + halfEdge},
            }};
            for (const glm::dvec2 midpoint : edgeMidpoints) {
                sampleElevationAtChart(chartRadialDirection(midpoint, planetRadiusMeters));
            }
        }
        if (skippedMesoscaleForCulling) {
            constexpr double mesoscaleCullingReliefMarginMeters = 64.0;
            localMinimum -= mesoscaleCullingReliefMarginMeters;
            localMaximum += mesoscaleCullingReliefMarginMeters;
        }
        const bool hasOceanWindWaves = planetary->hasAuthoritativeSurfaceWater &&
                                       !planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.empty();
        const double smoothInteriorFloor = (planetary->hasSolidifiedBasaltCrust || hasOceanWindWaves) ? 16.0 : 4.0;
        double interiorReliefPadding = smoothInteriorFloor;
        if (hasRegionalRelief && !allProbesSmoothMoltenOrAbyssal) {
            const double fineChunkFloor =
                planetary->hasImpactCraters ? 48.0 : std::min(48.0, std::max(smoothInteriorFloor, 3.0 * edge));
            interiorReliefPadding = std::clamp(0.65 * edge, fineChunkFloor, 1'200.0);
        }
        const double verticalMargin = std::max(interiorReliefPadding, 0.25 * (localMaximum - localMinimum));
        // Pass 1 translucent water chunks (<= 32 m) lower open-water seabeds down to -64 m below waterline and emit
        // submerged sea-ice keels, while 64 m Pass 1 water chunks drop a 72 m underwater closing skirt along the
        // 32 m <-> 64 m boundary. Cover both with 72.0 m downward padding so grazing/steep views never frustum-cull
        // submerged seabeds or closing skirts.
        const double translucentSeabedPadding =
            (planetary->hasAuthoritativeSurfaceWater &&
             static_cast<float>(chunk.edgeMeters) <= 2.0f * maximumTranslucentWaterChunkMeters)
                ? (maximumOpaqueSeabedDepthBelowWaterMeters + 8.0)
                : 0.0;
        const double downwardVerticalMargin = std::max(verticalMargin, translucentSeabedPadding);
        chunkMinimumElevation = std::max(globalMinimumElevation, localMinimum - downwardVerticalMargin);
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
        .lastUsedFrame = 0U,
        .bakedWithNonBlockingFallback = false,
        .hasActiveElevationUnion = false,
    };
}

} // namespace derivean::render::world
