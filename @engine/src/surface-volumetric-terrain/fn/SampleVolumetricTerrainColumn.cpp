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
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

VolumetricTerrainColumnContext sampleVolumetricTerrainColumn(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPositionMeters, std::uint32_t& triangleHintInOut, double filterWidthMeters,
    double sculptingLevelOfDetailWeight, const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters) noexcept {
    VolumetricTerrainColumnContext context{};
    context.chartPositionMeters = chartPositionMeters;
    context.planetSeed = planetary.planetSeed != 0U ? planetary.planetSeed : volumetricDefaultPlanetSeed;
    context.sculptingLevelOfDetailWeight = std::clamp(sculptingLevelOfDetailWeight, 0.0, 1.0);
    if (!planetary.grid || !(radiusMeters > 0.0)) {
        return context;
    }

    const glm::dvec2 angularOffset = chartPositionMeters / radiusMeters;
    const glm::dvec3 directionUnit =
        glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {angularOffset.x, 1.0, angularOffset.y}));
    context.surfaceDirectionUnit = directionUnit;
    context.planetFixedSurfaceMeters = directionUnit * radiusMeters;

    const auto located = surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(
        planetary, directionUnit, triangleHintInOut, false, singleTriangleRegion);
    if (located.cachedProcessCorners != nullptr) {
        const auto& directions = planetary.grid->cellDirections;
        std::array<glm::dvec3, 3U> cornerDirections{};
        bool allDirectionsValid = true;
        for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t cellIndex = located.vertexCellIndices[cornerSlot];
            if (cellIndex >= directions.size()) {
                allDirectionsValid = false;
                break;
            }
            cornerDirections[cornerSlot] = {directions[cellIndex].coordinateX, directions[cellIndex].coordinateY,
                                            directions[cellIndex].coordinateZ};
        }
        context.processPoint = surfaceExplorer::interpolateSurfaceProcessCornerSamples(
            *located.cachedProcessCorners, located.barycentricWeights, true,
            allDirectionsValid ? &cornerDirections : nullptr, allDirectionsValid ? &directionUnit : nullptr);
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

    const double rawSoilMeters = std::max<double>(0.0, static_cast<double>(context.processPoint.soilThicknessMeters));
    context.soilThicknessMeters = (context.hasWater || context.hasAuthoritativeMoltenSurface)
                                      ? 0.0
                                      : std::clamp(rawSoilMeters, 0.0, volumetricMaximumClaySoilThicknessMeters);

    // Consolidated sea ice carries exact Archimedes freeboard in solidBedElevationMeters; never stack extra
    // continental snow or glacier thickness on water-bearing columns.
    const bool cryosphereThermallyAllowed =
        !context.hasWater && !context.hasAuthoritativeMoltenSurface &&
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

    const glm::dvec3 foldPoint =
        context.planetFixedSurfaceMeters + directionUnit * (0.15 * context.solidBedElevationMeters);
    const double foldAmplitude =
        1.40 + 4.40 * context.brittleDamage + 2.60 * context.stratigraphyContext.sedimentaryStratigraphyWeight;
    context.tectonicFoldWarpMeters =
        foldAmplitude *
        (0.66 * detail::evaluateScaledVolumetricGradientNoise(foldPoint, 64.0, context.planetSeed ^ 0xA3C59AC31122ULL) +
         0.34 * detail::evaluateScaledVolumetricGradientNoise(foldPoint, 22.0, context.planetSeed ^ 0x5D1E7F293344ULL));

    glm::dvec3 sphereEast{};
    glm::dvec3 sphereNorth{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(directionUnit, sphereEast, sphereNorth);
    const double rawStrikeEast = static_cast<double>(context.processPoint.principalStrikeEast);
    const double rawStrikeNorth = static_cast<double>(context.processPoint.principalStrikeNorth);
    const double rawStrikeLength = std::hypot(rawStrikeEast, rawStrikeNorth);
    const glm::dvec3 worldStrikeUnit =
        (std::isfinite(rawStrikeLength) && rawStrikeLength > 1.0e-8)
            ? ((rawStrikeEast * sphereEast + rawStrikeNorth * sphereNorth) / rawStrikeLength)
            : sphereEast;
    const double polarStrikeGate =
        simulation::math::evaluateSmoothStep(0.05, 0.20, std::hypot(directionUnit.x, directionUnit.z));
    constexpr double dipWavelengthMeters = 110.0;
    const double dipAmplitudeMeters = 0.55 * dipWavelengthMeters * std::tan(context.beddingDipRadians);
    const glm::dvec3 strikeSpanMeters = worldStrikeUnit * (42.0 * polarStrikeGate);
    const double noiseCenter = detail::evaluateScaledVolumetricGradientNoise(
        context.planetFixedSurfaceMeters, dipWavelengthMeters, context.planetSeed ^ 0xD1B54A32D192ED03ULL);
    const double noisePlusStrike =
        detail::evaluateScaledVolumetricGradientNoise(context.planetFixedSurfaceMeters + strikeSpanMeters,
                                                      dipWavelengthMeters, context.planetSeed ^ 0xD1B54A32D192ED03ULL);
    const double noiseMinusStrike =
        detail::evaluateScaledVolumetricGradientNoise(context.planetFixedSurfaceMeters - strikeSpanMeters,
                                                      dipWavelengthMeters, context.planetSeed ^ 0xD1B54A32D192ED03ULL);
    context.beddingDipOffsetMeters =
        dipAmplitudeMeters * (0.40 * noiseCenter + 0.30 * (noisePlusStrike + noiseMinusStrike));
    return context;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
