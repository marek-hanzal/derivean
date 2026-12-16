#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

glm::dvec3 computeSurfaceChartDirection(const SurfaceExplorer& explorer, glm::dvec2 positionMeters,
                                        double radiusMeters) noexcept {
    const glm::dvec2 slope = positionMeters / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

SurfaceChunkSampling planSurfaceChunkSampling(glm::vec4 chunk, const SurfaceRelief& relief,
                                              const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                              double radiusMeters, bool ignoreLocalFlow) noexcept {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const double farEdgeMeters = static_cast<double>(chunk.z) + borderPaddingMeters;
    const std::array<glm::dvec2, 4U> cornerCharts{
        origin + glm::dvec2{-borderPaddingMeters, -borderPaddingMeters},
        origin + glm::dvec2{farEdgeMeters, -borderPaddingMeters},
        origin + glm::dvec2{-borderPaddingMeters, farEdgeMeters},
        origin + glm::dvec2{farEdgeMeters, farEdgeMeters},
    };
    const std::array corners{
        computeSurfaceChartDirection(explorer, cornerCharts[0U], radiusMeters),
        computeSurfaceChartDirection(explorer, cornerCharts[1U], radiusMeters),
        computeSurfaceChartDirection(explorer, cornerCharts[2U], radiusMeters),
        computeSurfaceChartDirection(explorer, cornerCharts[3U], radiusMeters),
    };

    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    if (planetary.hasSurfaceGaps || chunk.z >= continuousHeightfieldMinimumChunkMeters ||
        ((planetary.hasImpactCraters || (planetary.usesCrustalSurfaceGrid && !planetary.isUniformElevation)) &&
         chunk.z >= static_cast<float>(smallestSurfaceChunkMeters))) {
        if (hasValidPlanetarySurfaceRelief(planetary) && planetary.grid != nullptr && planetary.interpolateDelaunay) {
            const glm::dvec3 frontCorner = corners.front();
            const auto location = derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *planetary.grid, {frontCorner.x, frontCorner.y, frontCorner.z}, hintTriangleIndex);
            return {chunk, location.triangleIndex, std::nullopt};
        }
        return {chunk, invalidDelaunayTriangleHint, std::nullopt};
    }

    const bool highSpeedFlight =
        explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                      explorer.lastObservedFlightVelocityMetersPerSecond.y) > 150.0;
    const glm::dvec3 observerSurfacePoint = projectSurfaceChart(explorer.chartMeters, radiusMeters);
    const auto computeAnchorDistanceMeters = [&](glm::dvec2 chartPoint) noexcept -> double {
        return glm::length(projectSurfaceChart(chartPoint, radiusMeters) - observerSurfacePoint);
    };
    double firstElevationMeters = 0.0;
    const engine::regionalCrustCascade::RegionalCascadeSamplingOptions firstCascadeOptions{
        .anchorDistanceMeters = computeAnchorDistanceMeters(cornerCharts.front()),
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = highSpeedFlight,
    };
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), hintTriangleIndex,
                                                            &firstElevationMeters, &firstCascadeOptions);
    if (!ignoreLocalFlow && relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                           origin - glm::dvec2{borderPaddingMeters},
                                           origin + glm::dvec2{farEdgeMeters})) {
        return {chunk, firstSample.triangleIndex, std::nullopt};
    }

    double minimumElevation = firstElevationMeters;
    double maximumElevation = firstElevationMeters;
    const float firstTemperature = firstSample.surfaceTemperatureKelvin;
    float minimumTemperature = firstTemperature;
    float maximumTemperature = firstTemperature;
    glm::vec3 minimumAlbedo = firstSample.matteAlbedoRgb;
    glm::vec3 maximumAlbedo = firstSample.matteAlbedoRgb;
    glm::vec3 albedoSum = firstSample.matteAlbedoRgb;
    float temperatureSum = firstTemperature;
    bool sameTriangleAndColumn = true;

    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevationMeters = 0.0;
        const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cornerCascadeOptions{
            .anchorDistanceMeters = computeAnchorDistanceMeters(cornerCharts[cornerIndex]),
            .forceAuthoritativeStageB = false,
            .allowNonBlockingVisualFallback = highSpeedFlight,
        };
        const auto sample = samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], hintTriangleIndex,
                                                           &cornerElevationMeters, &cornerCascadeOptions);
        if (sample.triangleIndex != firstSample.triangleIndex || sample.column != firstSample.column) {
            sameTriangleAndColumn = false;
            break;
        }
        const float sampleTemperature = sample.surfaceTemperatureKelvin;
        minimumElevation = std::min(minimumElevation, cornerElevationMeters);
        maximumElevation = std::max(maximumElevation, cornerElevationMeters);
        minimumTemperature = std::min(minimumTemperature, sampleTemperature);
        maximumTemperature = std::max(maximumTemperature, sampleTemperature);
        minimumAlbedo = glm::min(minimumAlbedo, sample.matteAlbedoRgb);
        maximumAlbedo = glm::max(maximumAlbedo, sample.matteAlbedoRgb);
        albedoSum += sample.matteAlbedoRgb;
        temperatureSum += sampleTemperature;
    }

    if (sameTriangleAndColumn) {
        const double bandCenterMeters = surfaceVoxelColumnElevationMeters(firstSample.column);
        const double safeHalfBandMeters = 0.45 * surfaceVoxelHeightMeters;
        const glm::vec3 albedoSpan = maximumAlbedo - minimumAlbedo;
        const float maximumAlbedoSpan = std::max({albedoSpan.r, albedoSpan.g, albedoSpan.b});
        if (minimumElevation >= bandCenterMeters - safeHalfBandMeters &&
            maximumElevation <= bandCenterMeters + safeHalfBandMeters &&
            (maximumTemperature - minimumTemperature) <= 1.5f && maximumAlbedoSpan <= 0.004f) {
            const glm::vec3 averagedAlbedo = 0.25f * albedoSum;
            return {chunk, firstSample.triangleIndex,
                    SampledSurfaceCell{
                        .column = firstSample.column,
                        .surfaceTemperatureKelvin = 0.25f * temperatureSum,
                        .matteAlbedoRgb = averagedAlbedo,
                        .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(averagedAlbedo),
                    }};
        }
    }

    return {chunk, firstSample.triangleIndex, std::nullopt};
}

} // namespace derivean::render::world
