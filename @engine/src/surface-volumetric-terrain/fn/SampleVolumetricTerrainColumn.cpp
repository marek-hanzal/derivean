#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

[[nodiscard]] glm::dvec2 projectStrikeToChartBasis(const surfaceExplorer::SurfaceExplorer& explorer,
                                                   const glm::dvec3& directionUnit, double strikeEast,
                                                   double strikeNorth) noexcept {
    glm::dvec3 sphereEast{}, sphereNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(directionUnit, sphereEast, sphereNorth);
    const glm::dvec3 worldStrike = strikeEast * sphereEast + strikeNorth * sphereNorth;
    glm::dvec2 chartStrike{glm::dot(worldStrike, explorer.east), glm::dot(worldStrike, explorer.south)};
    const double length = glm::length(chartStrike);
    if (!std::isfinite(length) || length <= 1.0e-8) {
        return {1.0, 0.0};
    }
    chartStrike /= length;
    if (chartStrike.x < 0.0 || (chartStrike.x == 0.0 && chartStrike.y < 0.0)) {
        chartStrike = -chartStrike;
    }
    return chartStrike;
}

} // namespace

VolumetricTerrainColumnContext sampleVolumetricTerrainColumn(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPositionMeters, glm::dvec2 observerChartMeters,
    std::uint32_t& triangleHintInOut, double filterWidthMeters,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters) noexcept {
    VolumetricTerrainColumnContext context{};
    context.chartPositionMeters = chartPositionMeters;
    context.planetSeed = planetary.planetSeed != 0U ? planetary.planetSeed : volumetricDefaultPlanetSeed;
    context.horizonTaperWeight = detail::computeVolumetricHorizonTaperWeight(chartPositionMeters, observerChartMeters);
    if (!planetary.grid || !(radiusMeters > 0.0)) {
        return context;
    }

    const glm::dvec2 angularOffset = chartPositionMeters / radiusMeters;
    const glm::dvec3 directionUnit =
        glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {angularOffset.x, 1.0, angularOffset.y}));
    context.surfaceDirectionUnit = directionUnit;

    const auto located = surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(
        planetary, directionUnit, triangleHintInOut, false, singleTriangleRegion);
    if (located.cachedProcessCorners != nullptr) {
        context.processPoint = surfaceExplorer::interpolateSurfaceProcessCornerSamples(
            *located.cachedProcessCorners, located.barycentricWeights, true);
    } else if (planetary.processFields.valid &&
               planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        context.processPoint = surfaceExplorer::interpolateSurfaceProcessPoint(
            planetary.processFields, planetary.cellPlasticDamages, located.vertexCellIndices,
            located.barycentricWeights, true, planetary.grid->cellDirections, &directionUnit);
    }

    double sampledElevationMeters = 0.0;
    const surfaceExplorer::SurfaceMaterialSample materialSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, directionUnit, triangleHintInOut, &sampledElevationMeters, nullptr, regionalImpactCraters, false,
        singleTriangleRegion, filterWidthMeters);

    context.surfaceTemperatureKelvin = materialSample.surfaceTemperatureKelvin;
    context.matteAlbedoRgb = materialSample.matteAlbedoRgb;
    context.layerStack = materialSample.layerStack;
    context.opticalProperties = materialSample.opticalProperties;

    const auto& ocean = materialSample.oceanSurfaceDecomposition;
    context.hasWater = ocean.hasWater;
    context.waterSurfaceElevationMeters = ocean.hasWater ? ocean.waterSurfaceReferenceElevationMeters : -1.0e6;
    if (!ocean.hasWater) {
        context.solidBedElevationMeters = sampledElevationMeters;
    } else if (ocean.seaIceBlendWeight >= volumetricConsolidatedSeaIceThreshold) {
        context.consolidatedSeaIce = true;
        context.solidBedElevationMeters = ocean.waterSurfaceReferenceElevationMeters +
                                          ocean.liquidWaveDisplacementMeters +
                                          std::max(0.0, ocean.seaIceFreeboardDeltaMeters);
        if (glm::dot(ocean.seaIceSurfaceAlbedoRgb, ocean.seaIceSurfaceAlbedoRgb) > 1.0e-12f) {
            context.matteAlbedoRgb = ocean.seaIceSurfaceAlbedoRgb;
        }
    } else {
        const double quantizedFloor =
            std::round((ocean.waterSurfaceReferenceElevationMeters - volumetricOpaqueSeabedMaximumDepthMeters) / 8.0) *
            8.0;
        const double clampedFloor = std::min(quantizedFloor, ocean.waterSurfaceReferenceElevationMeters);
        context.solidBedElevationMeters = std::max(ocean.solidBedElevationMeters, clampedFloor);
        if (glm::dot(ocean.dryBedAlbedoRgb, ocean.dryBedAlbedoRgb) > 1.0e-12f) {
            context.matteAlbedoRgb = ocean.dryBedAlbedoRgb;
        }
    }

    const double moltenTemperatureGate = simulation::math::evaluateSmoothStep(
        volumetricMoltenTemperatureLowerKelvin, volumetricMoltenTemperatureUpperKelvin,
        static_cast<double>(materialSample.surfaceTemperatureKelvin));
    const double moltenLiquidGate =
        simulation::math::evaluateSmoothStep(volumetricMoltenLiquidLowerFraction, volumetricMoltenLiquidUpperFraction,
                                             static_cast<double>(materialSample.liquidMassFraction));
    const double moltenActivity = std::max(
        {moltenTemperatureGate, moltenLiquidGate,
         (planetary.hasAuthoritativeMoltenSurface && materialSample.mobileFluidDepthMeters > 0.01f) ? 1.0 : 0.0});
    context.moltenSuppressionWeight = (planetary.hasAuthoritativeMoltenSurface || moltenActivity > 0.0)
                                          ? (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.45, moltenActivity))
                                          : 1.0;
    context.hasAuthoritativeMoltenSurface =
        (planetary.hasAuthoritativeMoltenSurface && moltenActivity > 0.05) || context.moltenSuppressionWeight < 0.5;

    const glm::dvec2 strikeChart = projectStrikeToChartBasis(
        explorer, directionUnit, static_cast<double>(context.processPoint.principalStrikeEast),
        static_cast<double>(context.processPoint.principalStrikeNorth));
    context.strikeEast = strikeChart.x;
    context.strikeSouth = strikeChart.y;
    context.brittleDamage = std::clamp<double>(context.processPoint.brittleDamage, 0.0, 1.0);
    context.macroSlopeMagnitude = std::max<double>(0.0, static_cast<double>(context.processPoint.macroSlopeMagnitude));

    const double aridClimate =
        simulation::math::evaluateSmoothStep(0.85, 2.20, static_cast<double>(context.processPoint.budykoAridityIndex));
    const double humidRatio = 1.0 - simulation::math::evaluateSmoothStep(
                                        0.75, 1.85, static_cast<double>(context.processPoint.budykoAridityIndex));
    context.stratigraphyContext = surfaceExplorer::detail::fluvial::buildSedimentaryStratigraphyContext(
        context.processPoint, context.macroSlopeMagnitude, context.brittleDamage, aridClimate, humidRatio);
    const double polaritySign = context.processPoint.scarpPolarityCrossStrike < 0.0f ? -1.0 : 1.0;
    const double deformationTilt =
        0.04 + 0.24 * context.brittleDamage + 0.14 * std::min(context.macroSlopeMagnitude, 1.0);
    context.beddingDipRadians = polaritySign * std::clamp(deformationTilt, 0.02, 0.44);
    const double competentShare =
        std::clamp(context.stratigraphyContext.sandstoneShare + context.stratigraphyContext.carbonateShare, 0.0, 1.0);
    context.rockResistanceScale = std::clamp(
        0.35 + 0.45 * competentShare + 0.20 * static_cast<double>(context.processPoint.felsicSilicateFraction) -
            0.25 * context.stratigraphyContext.shaleShare,
        0.15, 0.95);

    const bool openWaterSubmerged = context.hasWater && !context.consolidatedSeaIce;
    const double rawSoilMeters = std::max<double>(static_cast<double>(context.processPoint.soilThicknessMeters),
                                                  0.42 * static_cast<double>(context.layerStack.soilCoverFraction));
    context.soilThicknessMeters = (openWaterSubmerged || context.hasAuthoritativeMoltenSurface)
                                      ? 0.0
                                      : std::clamp(rawSoilMeters, 0.0, volumetricMaximumClaySoilThicknessMeters);

    const bool cryosphereThermallyAllowed =
        !openWaterSubmerged && !context.hasAuthoritativeMoltenSurface &&
        static_cast<double>(context.surfaceTemperatureKelvin) <= volumetricCryosphereWarmCutoffKelvin;
    if (cryosphereThermallyAllowed) {
        const double snowFraction = std::clamp(
            std::max<double>(context.layerStack.snowBlanketFraction, context.processPoint.equilibriumSnowIceFraction),
            0.0, 1.0);
        if (snowFraction > 0.04) {
            context.snowBlanketThicknessMeters =
                volumetricSnowMinimumThicknessMeters +
                (volumetricSnowMaximumThicknessMeters - volumetricSnowMinimumThicknessMeters) * snowFraction;
        }
        const double glacierFraction =
            std::clamp(std::max<double>(context.processPoint.equilibriumGlacierFraction,
                                        static_cast<double>(context.layerStack.glacialBlueIceFraction) * snowFraction),
                       0.0, 1.0);
        if (glacierFraction > 0.06) {
            context.glacialBlueIceThicknessMeters =
                volumetricGlacialIceMinimumThicknessMeters +
                (volumetricGlacialIceMaximumThicknessMeters - volumetricGlacialIceMinimumThicknessMeters) *
                    glacierFraction;
        }
    }

    const glm::dvec3 foldPoint{chartPositionMeters.x, context.solidBedElevationMeters * 0.15, chartPositionMeters.y};
    const double foldAmplitude =
        0.65 + 2.8 * context.brittleDamage + 1.8 * context.stratigraphyContext.sedimentaryStratigraphyWeight;
    context.tectonicFoldWarpMeters =
        foldAmplitude *
        (0.68 * detail::evaluateScaledVolumetricGradientNoise(foldPoint, 44.0, context.planetSeed ^ 0xA3C59AC31122ULL) +
         0.32 * detail::evaluateScaledVolumetricGradientNoise(foldPoint, 17.0, context.planetSeed ^ 0x5D1E7F293344ULL));
    return context;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
