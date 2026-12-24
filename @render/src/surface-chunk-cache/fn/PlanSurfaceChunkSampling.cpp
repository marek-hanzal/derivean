#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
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

    const auto computeCornerTriangleHint = [&]() noexcept -> std::uint32_t {
        if (planetary.grid == nullptr || !planetary.interpolateDelaunay) {
            return invalidDelaunayTriangleHint;
        }
        std::uint32_t localHint = invalidDelaunayTriangleHint;
        const glm::dvec3 unit = corners.front();
        const auto location = ::derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
            *planetary.grid, {unit.x, unit.y, unit.z}, localHint);
        return location.triangleIndex;
    };

    if (chunk.z >= continuousHeightfieldMinimumChunkMeters ||
        ((planetary.hasImpactCraters || planetary.hasSolidifiedBasaltCrust || planetary.hasAuthoritativeSeaIce ||
          (planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms) ||
          (planetary.usesCrustalSurfaceGrid && !planetary.isUniformElevation)) &&
         chunk.z >= static_cast<float>(smallestSurfaceChunkMeters))) {
        return {chunk, computeCornerTriangleHint(), std::nullopt};
    }
    if (std::uint32_t gapTriangleHint = invalidDelaunayTriangleHint;
        planetary.hasSurfaceGaps &&
        chunkMayHavePlanetarySurfaceGaps(chunk, planetary, explorer, radiusMeters, gapTriangleHint)) {
        return {chunk, gapTriangleHint, std::nullopt};
    }
    const glm::dvec2 minimumPaddingOrigin = origin - glm::dvec2{borderPaddingMeters};
    const glm::dvec2 maximumPaddingCorner = origin + glm::dvec2{farEdgeMeters};
    if (!ignoreLocalFlow && relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters, minimumPaddingOrigin,
                                           maximumPaddingCorner)) {
        return {chunk, computeCornerTriangleHint(), std::nullopt};
    }
    if (relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
        engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief.liveBolideCraters, explorer, radiusMeters,
                                                                    minimumPaddingOrigin, maximumPaddingCorner)) {
        return {chunk, computeCornerTriangleHint(), std::nullopt};
    }
    if (relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
        engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief.liveSeismicEdits, explorer, radiusMeters,
                                                                     minimumPaddingOrigin, maximumPaddingCorner)) {
        return {chunk, computeCornerTriangleHint(), std::nullopt};
    }

    const bool highSpeedFlight = isHighSpeedSurfaceFlight(explorer);
    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    double firstElevationMeters = 0.0;
    const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{.allowNonBlockingVisualFallback =
                                                                                          highSpeedFlight};
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), hintTriangleIndex,
                                                            &firstElevationMeters, &cascadeOptions);

    double minimumElevation = firstElevationMeters, maximumElevation = firstElevationMeters;
    const float firstTemperature = firstSample.surfaceTemperatureKelvin;
    float minimumTemperature = firstTemperature, maximumTemperature = firstTemperature;
    float temperatureSum = firstTemperature;
    glm::vec3 minimumAlbedo = firstSample.matteAlbedoRgb, maximumAlbedo = firstSample.matteAlbedoRgb;
    glm::vec3 albedoSum = firstSample.matteAlbedoRgb;
    const float firstLiquidWaterFraction = computeSurfaceMaterialLiquidWaterFraction(firstSample);
    const bool firstContinuousWaterMesh = computeSurfaceMaterialContinuousWaterMeshFlag(firstSample);
    float minimumLiquidWaterFraction = firstLiquidWaterFraction, maximumLiquidWaterFraction = firstLiquidWaterFraction;
    float liquidWaterFractionSum = firstLiquidWaterFraction;
    bool anyCornerContinuousWaterMesh = firstContinuousWaterMesh, allCornersSameContinuousWaterMesh = true;
    const bool firstHasWater = firstSample.oceanSurfaceDecomposition.hasWater;
    const double firstClampedSeabedElevation =
        firstHasWater ? computeClampedOpaqueSeabedElevationMeters(
                            firstSample.oceanSurfaceDecomposition.solidBedElevationMeters,
                            firstSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters,
                            firstSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters)
                      : firstElevationMeters;
    double minimumClampedSeabedElevation = firstClampedSeabedElevation;
    double maximumClampedSeabedElevation = firstClampedSeabedElevation;
    double waterDepthSum = firstHasWater ? firstSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters : 0.0;
    double waterReferenceElevationSum =
        firstHasWater ? firstSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters : 0.0;
    float minimumSeaIceBlend = firstHasWater ? firstSample.oceanSurfaceDecomposition.seaIceBlendWeight : 0.0f;
    float maximumSeaIceBlend = minimumSeaIceBlend;
    const auto packCornerOpticalKey = [](const SurfaceMaterialSample& sample) noexcept -> std::uint32_t {
        return packSurfaceOpticalAttributeBits(sample.opticalProperties, sample.surfaceTemperatureKelvin) |
               quantizeSurfaceSnowIceCover(sample.opticalProperties.snowIceCover);
    };
    const std::uint32_t firstOpticalKey = packCornerOpticalKey(firstSample);
    bool allCornersSameWaterPresence = true, sameTriangleAndColumn = true, allCornersSameOpticalAttributes = true;

    const ChunkMagmaCrustContext magmaCrustContext = makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    const auto cornerCanEvaluateMagmaCrust = [&](const SurfaceMaterialSample& cornerSample) noexcept -> bool {
        if (!magmaCrustContext.enabled) {
            return false;
        }
        const bool hasWindow = cornerSample.solidusTemperatureKelvin > 0.0f &&
                               cornerSample.liquidusTemperatureKelvin > cornerSample.solidusTemperatureKelvin;
        const double solidus =
            hasWindow ? cornerSample.solidusTemperatureKelvin : magmaCrustContext.solidusTemperatureKelvin;
        const double liquidus =
            hasWindow ? cornerSample.liquidusTemperatureKelvin : magmaCrustContext.liquidusTemperatureKelvin;
        const double percolation =
            (cornerSample.meltPercolationThreshold > 0.0f && cornerSample.meltPercolationThreshold < 1.0f)
                ? cornerSample.meltPercolationThreshold
                : magmaCrustContext.meltPercolationThreshold;
        const double bulkTemperature = resolveAuthoritativeMoltenBulkTemperatureKelvin(
            cornerSample.surfaceTemperatureKelvin, solidus, liquidus, cornerSample.mobileFluidDepthMeters,
            cornerSample.liquidMassFraction, percolation);
        return canEvaluateMagmaOceanCrust(bulkTemperature, solidus, liquidus, cornerSample.mobileFluidDepthMeters,
                                          cornerSample.hasNearbyMoltenFluid);
    };
    bool anyCornerCanEvaluateMagmaCrust = cornerCanEvaluateMagmaCrust(firstSample);
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevationMeters = 0.0;
        const auto sample = samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], hintTriangleIndex,
                                                           &cornerElevationMeters, &cascadeOptions);
        if (sample.triangleIndex != firstSample.triangleIndex || sample.column != firstSample.column) {
            sameTriangleAndColumn = false;
            break;
        }
        anyCornerCanEvaluateMagmaCrust = anyCornerCanEvaluateMagmaCrust || cornerCanEvaluateMagmaCrust(sample);
        const float sampleTemperature = sample.surfaceTemperatureKelvin;
        minimumElevation = std::min(minimumElevation, cornerElevationMeters);
        maximumElevation = std::max(maximumElevation, cornerElevationMeters);
        minimumTemperature = std::min(minimumTemperature, sampleTemperature);
        maximumTemperature = std::max(maximumTemperature, sampleTemperature);
        minimumAlbedo = glm::min(minimumAlbedo, sample.matteAlbedoRgb);
        maximumAlbedo = glm::max(maximumAlbedo, sample.matteAlbedoRgb);
        albedoSum += sample.matteAlbedoRgb;
        const float sampleLiquidWaterFraction = computeSurfaceMaterialLiquidWaterFraction(sample);
        const bool sampleContinuousWaterMesh = computeSurfaceMaterialContinuousWaterMeshFlag(sample);
        minimumLiquidWaterFraction = std::min(minimumLiquidWaterFraction, sampleLiquidWaterFraction);
        maximumLiquidWaterFraction = std::max(maximumLiquidWaterFraction, sampleLiquidWaterFraction);
        liquidWaterFractionSum += sampleLiquidWaterFraction;
        anyCornerContinuousWaterMesh = anyCornerContinuousWaterMesh || sampleContinuousWaterMesh;
        allCornersSameContinuousWaterMesh &= (sampleContinuousWaterMesh == firstContinuousWaterMesh);
        allCornersSameWaterPresence &= (sample.oceanSurfaceDecomposition.hasWater == firstHasWater);
        allCornersSameOpticalAttributes &= (packCornerOpticalKey(sample) == firstOpticalKey);
        if (firstHasWater && sample.oceanSurfaceDecomposition.hasWater) {
            const double cornerClampedSeabedElevation = computeClampedOpaqueSeabedElevationMeters(
                sample.oceanSurfaceDecomposition.solidBedElevationMeters,
                sample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters,
                sample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters);
            minimumClampedSeabedElevation = std::min(minimumClampedSeabedElevation, cornerClampedSeabedElevation);
            maximumClampedSeabedElevation = std::max(maximumClampedSeabedElevation, cornerClampedSeabedElevation);
            waterDepthSum += sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters;
            waterReferenceElevationSum += sample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters;
            minimumSeaIceBlend = std::min(minimumSeaIceBlend, sample.oceanSurfaceDecomposition.seaIceBlendWeight);
            maximumSeaIceBlend = std::max(maximumSeaIceBlend, sample.oceanSurfaceDecomposition.seaIceBlendWeight);
        }
        temperatureSum += sampleTemperature;
    }

    if (sameTriangleAndColumn && allCornersSameContinuousWaterMesh && allCornersSameWaterPresence &&
        allCornersSameOpticalAttributes && !anyCornerCanEvaluateMagmaCrust) {
        const double bandCenterMeters = surfaceVoxelColumnElevationMeters(firstSample.column);
        const double safeHalfBandMeters = (maximumLiquidWaterFraction > 0.0f || anyCornerContinuousWaterMesh)
                                              ? 0.001
                                              : (0.45 * surfaceVoxelHeightMeters);
        const glm::vec3 albedoSpan = maximumAlbedo - minimumAlbedo;
        const float maximumAlbedoSpan = std::max({albedoSpan.r, albedoSpan.g, albedoSpan.b});
        const double seabedBandCenterMeters =
            firstHasWater ? surfaceVoxelColumnElevationMeters(makeSurfaceVoxelColumn(firstClampedSeabedElevation))
                          : 0.0;
        const bool uniformWaterSeabed =
            !firstHasWater ||
            (minimumClampedSeabedElevation >= seabedBandCenterMeters - 0.45 * surfaceVoxelHeightMeters &&
             maximumClampedSeabedElevation <= seabedBandCenterMeters + 0.45 * surfaceVoxelHeightMeters &&
             (maximumSeaIceBlend - minimumSeaIceBlend) <= 0.05f);
        if (uniformWaterSeabed && minimumElevation >= bandCenterMeters - safeHalfBandMeters &&
            maximumElevation <= bandCenterMeters + safeHalfBandMeters &&
            (maximumTemperature - minimumTemperature) <= 1.5f && maximumAlbedoSpan <= 0.004f &&
            (maximumLiquidWaterFraction - minimumLiquidWaterFraction) <= 0.05f) {
            const glm::vec3 averagedAlbedo = 0.25f * albedoSum;
            OceanAndSeaIceSurfaceDecomposition uniformOcean = firstSample.oceanSurfaceDecomposition;
            if (firstHasWater) {
                uniformOcean.effectiveWaterDepthMeters = 0.25 * waterDepthSum;
                uniformOcean.planetaryWaterDepthMeters = 0.25 * waterDepthSum;
                uniformOcean.waterSurfaceReferenceElevationMeters = 0.25 * waterReferenceElevationSum;
            }
            return {chunk, firstSample.triangleIndex,
                    SampledSurfaceCell{
                        .column = firstSample.column,
                        .surfaceTemperatureKelvin = 0.25f * temperatureSum,
                        .matteAlbedoRgb = averagedAlbedo,
                        .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(
                            averagedAlbedo, 0.25f * liquidWaterFractionSum, firstContinuousWaterMesh,
                            firstSample.opticalProperties.snowIceCover),
                        .opticalProperties = firstSample.opticalProperties,
                    },
                    uniformOcean};
        }
    }

    return {chunk, firstSample.triangleIndex, std::nullopt};
}

} // namespace derivean::render::world
