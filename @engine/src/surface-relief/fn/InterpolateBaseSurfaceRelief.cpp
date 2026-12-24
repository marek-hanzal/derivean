#include "surface-relief/fn/InterpolateBaseSurfaceRelief.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {
namespace {

[[nodiscard]] SurfaceMaterialSample sampleNearestPlanetaryCell(const PlanetarySurfaceRelief& relief,
                                                               const LocatedPlanetaryDelaunayTriangle& located,
                                                               double& elevationMetersOut) noexcept {
    SurfaceMaterialSample sample{};
    const std::size_t cellIndex = located.nearestCellIndex;
    sample.nearestColumnIndex = located.nearestCellIndex;
    sample.triangleIndex = located.triangleIndex;
    sample.column = relief.cellColumns[cellIndex];
    sample.surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex);
    sample.matteAlbedoRgb = readPlanetaryCellMatteAlbedoRgb(relief, cellIndex);
    if (cellIndex < relief.cellOpticalProperties.size()) {
        sample.opticalProperties = relief.cellOpticalProperties[cellIndex];
    }
    elevationMetersOut = relief.cellElevationsMeters[cellIndex];
    if (relief.hasAuthoritativeSurfaceWater && cellIndex < relief.hydrosphere.cellWaterDepthMeters.size() &&
        relief.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f) {
        const double solidBedElevationMeters = elevationMetersOut;
        const glm::vec3 dryBedAlbedoRgb = sample.matteAlbedoRgb;
        const double waterDepthMeters = static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex]);
        const double iceFraction =
            (relief.hasAuthoritativeSeaIce && cellIndex < relief.hydrosphere.cellSurfaceIceFraction.size())
                ? static_cast<double>(relief.hydrosphere.cellSurfaceIceFraction[cellIndex])
                : 0.0;
        const double clampedIceFraction = std::clamp(iceFraction, 0.0, 1.0);
        const double cellIceThicknessMeters =
            (relief.hasAuthoritativeSeaIce && cellIndex < relief.hydrosphere.cellSeaIceThicknessMeters.size())
                ? std::max(0.0, static_cast<double>(relief.hydrosphere.cellSeaIceThicknessMeters[cellIndex]))
                : 0.0;
        const double inFloeIceThicknessMeters =
            clampedIceFraction > 0.0
                ? std::min(cellIceThicknessMeters / std::max(clampedIceFraction, 0.05),
                           waterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio)
                : 0.0;
        const double seaIceDraftMeters = std::min(
            inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceDraftRatio * clampedIceFraction,
            waterDepthMeters);
        elevationMetersOut = relief.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
        sample.column = makeSurfaceVoxelColumn(elevationMetersOut);
        const glm::vec3 subsurfaceWaterAlbedo = evaluatePopeFryWaterAlbedoRgb(dryBedAlbedoRgb, waterDepthMeters);
        const glm::vec3 seaIceSurfaceAlbedo =
            clampedIceFraction > 0.0 ? evaluateSeaIceTopAlbedoRgb(static_cast<double>(sample.surfaceTemperatureKelvin))
                                     : glm::vec3{0.0f};
        sample.matteAlbedoRgb = clampedIceFraction > 0.0 ? glm::mix(subsurfaceWaterAlbedo, seaIceSurfaceAlbedo,
                                                                    static_cast<float>(clampedIceFraction))
                                                         : subsurfaceWaterAlbedo;
        sample.oceanSurfaceDecomposition = OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = solidBedElevationMeters,
            .effectiveWaterDepthMeters = waterDepthMeters,
            .planetaryWaterDepthMeters = waterDepthMeters,
            .waterSurfaceReferenceElevationMeters = elevationMetersOut,
            .seaIceDraftMeters = seaIceDraftMeters,
            .seaIceBlendWeight = static_cast<float>(clampedIceFraction),
            .seaIceConcentrationFraction = static_cast<float>(clampedIceFraction),
            .seaIceThicknessMeters = static_cast<float>(inFloeIceThicknessMeters),
            .dryBedAlbedoRgb = dryBedAlbedoRgb,
            .seaIceSurfaceAlbedoRgb = seaIceSurfaceAlbedo,
            .hasWater = true,
            .hasNearbyWaterSurface = true,
        };
        populateNearestCellOceanWindWaveDecomposition(relief.hydrosphere, cellIndex, iceFraction,
                                                      sample.oceanSurfaceDecomposition);
        if (clampedIceFraction > 0.0) {
            applySeaIceSurfaceOpticalProperties(sample.opticalProperties, static_cast<float>(clampedIceFraction),
                                                static_cast<double>(sample.surfaceTemperatureKelvin));
        }
    }
    if (relief.hasAuthoritativeMoltenSurface) {
        sample.mobileFluidDepthMeters = relief.cellMobileFluidDepthMeters[cellIndex];
        sample.liquidMassFraction = relief.cellLiquidMassFractions[cellIndex];
        sample.solidusTemperatureKelvin = relief.cellSolidusTemperaturesKelvin[cellIndex];
        sample.liquidusTemperatureKelvin = relief.cellLiquidusTemperaturesKelvin[cellIndex];
        sample.meltPercolationThreshold = relief.cellMeltPercolationThresholds[cellIndex];
        sample.hasNearbyMoltenFluid = relief.cellHasNearbyMoltenFluid[cellIndex] != 0U;
    }
    sample.opticalProperties =
        sanitizeSurfaceOpticalProperties(sample.opticalProperties, sample.surfaceTemperatureKelvin);
    return sample;
}

} // namespace

SurfaceMaterialSample buildPlanetaryMaterialSample(const PlanetarySurfaceRelief& relief,
                                                   const UnifiedCrustalPointEvaluation& evaluated,
                                                   const LocatedPlanetaryDelaunayTriangle& located) noexcept {
    SurfaceMaterialSample sample{};
    sample.nearestColumnIndex = located.nearestCellIndex;
    sample.triangleIndex = located.triangleIndex;
    sample.column = makeSurfaceVoxelColumn(evaluated.elevationMeters);
    sample.surfaceTemperatureKelvin = evaluated.effectiveTemperatureKelvin;
    sample.matteAlbedoRgb = evaluated.matteAlbedoRgb;
    sample.stratigraphy = evaluated.stratigraphy;
    sample.mobileFluidDepthMeters = std::max(located.mobileFluidDepthMeters, evaluated.mobileFluidDepthMeters);
    sample.liquidMassFraction = located.liquidMassFraction;
    sample.solidusTemperatureKelvin = located.solidusTemperatureKelvin;
    sample.liquidusTemperatureKelvin = located.liquidusTemperatureKelvin;
    sample.meltPercolationThreshold = located.meltPercolationThreshold;
    sample.hasNearbyMoltenFluid = located.hasNearbyMoltenFluid;
    sample.impactCraterOptical = evaluated.impactCraterOptical;
    sample.oceanSurfaceDecomposition = evaluated.oceanSurfaceDecomposition;
    sample.opticalProperties =
        sanitizeSurfaceOpticalProperties(evaluated.opticalProperties, sample.surfaceTemperatureKelvin);
    if (evaluated.hasOverhangGap && evaluated.overhangCeilingElevationMeters > evaluated.overhangFloorElevationMeters) {
        constexpr std::int32_t minimumRoofSlabLayers = 4; // >= 1.0 m solid intact bedrock roof slab
        const std::int32_t floorLayer =
            makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangFloorElevationMeters)).topLayer;
        const std::int32_t rawCeilingLayer =
            makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangCeilingElevationMeters)).topLayer;
        const std::int32_t roofTopLayer =
            std::max(sample.column.topLayer,
                     makeSurfaceVoxelColumn(static_cast<double>(evaluated.overhangRoofElevationMeters)).topLayer);
        const std::int32_t clampedCeilingLayer = std::min(rawCeilingLayer, roofTopLayer - minimumRoofSlabLayers);
        if (clampedCeilingLayer > floorLayer) {
            sample.column.topLayer = roofTopLayer;
            sample.column.floorLayer = floorLayer;
            sample.column.ceilingLayer = clampedCeilingLayer;
        }
    } else if (relief.hasSurfaceGaps) {
        const auto& nearestColumn = relief.cellColumns[located.nearestCellIndex];
        if (hasSurfaceGap(nearestColumn) && nearestColumn.ceilingLayer < sample.column.topLayer) {
            sample.column.floorLayer = nearestColumn.floorLayer;
            sample.column.ceilingLayer = nearestColumn.ceilingLayer;
        }
    }
    return sample;
}

SurfaceMaterialSample samplePlanetarySurfaceWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut, const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters, bool elevationOnly,
    const SingleDelaunayTriangleRegion* singleTriangleRegion, double filterWidthMeters) noexcept {
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = 0.0;
        }
        return SurfaceMaterialSample{};
    }
    const auto located = locatePlanetaryDelaunayTriangleWithHint(relief, surfaceDirection, hintTriangleIndex,
                                                                 elevationOnly, singleTriangleRegion);
    if (!relief.interpolateDelaunay) {
        double cellElevationMeters = 0.0;
        const SurfaceMaterialSample sample = sampleNearestPlanetaryCell(relief, located, cellElevationMeters);
        if (continuousElevationOut != nullptr) {
            *continuousElevationOut = cellElevationMeters;
        }
        return sample;
    }
    const auto evaluated = evaluatePlanetarySurfacePointWithCascade(
        relief, located.direction, located.nearestCellIndex, located.vertexElevations, located.vertexDamages,
        located.vertexHorizons, located.vertexSlopes, located.vertexStratigraphy, located.barycentricWeights,
        located.surfaceTemperatureKelvin, located.fallbackAlbedo, cascadeOptions, regionalImpactCraters,
        &located.vertexCellIndices, elevationOnly, filterWidthMeters,
        located.hasProcessSample ? &located.processSample : nullptr);
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = evaluated.elevationMeters;
    }
    return buildPlanetaryMaterialSample(relief, evaluated, located);
}

DualStageSurfaceMaterialSample samplePlanetarySurfaceDualStageWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking, PlanetaryCascadeTileFootprint* footprint,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters, bool elevationOnly,
    const SingleDelaunayTriangleRegion* singleTriangleRegion, double filterWidthMeters) {
    DualStageSurfaceMaterialSample output{};
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        return output;
    }
    const auto located = locatePlanetaryDelaunayTriangleWithHint(relief, surfaceDirection, hintTriangleIndex,
                                                                 elevationOnly, singleTriangleRegion);
    if (!relief.interpolateDelaunay) {
        output.primary = sampleNearestPlanetaryCell(relief, located, output.primaryElevationMeters);
        output.secondary = output.primary;
        output.secondaryElevationMeters = output.primaryElevationMeters;
        return output;
    }
    const auto evaluated = evaluatePlanetarySurfaceDualStagePoint(
        relief, located.direction, located.nearestCellIndex, located.vertexElevations, located.vertexDamages,
        located.vertexHorizons, located.vertexSlopes, located.vertexStratigraphy, located.barycentricWeights,
        located.surfaceTemperatureKelvin, located.fallbackAlbedo, evaluationMode, cacheOnlyNonBlocking, footprint,
        regionalImpactCraters, &located.vertexCellIndices, elevationOnly, filterWidthMeters,
        located.hasProcessSample ? &located.processSample : nullptr);
    output.primaryElevationMeters = evaluated.primary.elevationMeters;
    output.secondaryElevationMeters = evaluated.secondary.elevationMeters;
    output.primary = buildPlanetaryMaterialSample(relief, evaluated.primary, located);
    output.secondary = evaluated.hasDistinctSecondary
                           ? buildPlanetaryMaterialSample(relief, evaluated.secondary, located)
                           : output.primary;
    output.hasDistinctSecondary = evaluated.hasDistinctSecondary;
    return output;
}

SurfaceVoxelColumn readPlanetarySurfaceVoxelColumn(const PlanetarySurfaceRelief& relief,
                                                   glm::dvec3 surfaceDirection) noexcept {
    if (!hasValidPlanetarySurfaceRelief(relief)) {
        return {};
    }
    if (relief.isUniformElevation) {
        return relief.cellColumns.front();
    }
    std::uint32_t hint = invalidDelaunayTriangleHint;
    return samplePlanetarySurfaceWithHint(relief, surfaceDirection, hint, nullptr, nullptr, nullptr, true).column;
}

double readPlanetarySurfaceElevationMeters(const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection) noexcept {
    return surfaceVoxelColumnElevationMeters(readPlanetarySurfaceVoxelColumn(relief, surfaceDirection));
}

} // namespace derivean::engine::surfaceExplorer
