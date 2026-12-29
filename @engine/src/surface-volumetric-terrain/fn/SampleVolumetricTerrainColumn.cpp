#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "math/fn/Smoothstep.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"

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
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const surfaceExplorer::SurfaceRelief* liveRelief, bool includeDepositedVoxels) noexcept {
    VolumetricTerrainColumnContext context{};
    context.chartPositionMeters = chartPositionMeters;
    context.planetSeed = planetary.planetSeed != 0U ? planetary.planetSeed : volumetricDefaultPlanetSeed;
    context.sculptingLevelOfDetailWeight = std::clamp(sculptingLevelOfDetailWeight, 0.0, 1.0);
    context.voxelFilterWidthMeters = std::max(filterWidthMeters, 0.25);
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
    const auto& landform = materialSample.landformEvaluation;
    context.regionalSedimentaryBedResistance = std::clamp(landform.sedimentaryBedResistance, 0.0f, 1.0f);
    context.regionalCanyonWallExposure = std::clamp(landform.canyonWallExposure, 0.0f, 1.0f);
    context.regionalExposedBedrockBoost = std::clamp(landform.exposedBedrockBoost, 0.0f, 1.0f);
    context.regionalFaultFractureWeight = std::clamp(landform.regionalFaultFractureWeight, 0.0f, 1.0f);
    context.regionalValleyChannelWeight = std::clamp(landform.regionalValleyChannelWeight, 0.0f, 1.0f);
    context.regionalSedimentAlluviumDepthMeters = std::max(0.0f, landform.regionalSedimentAlluviumDepthMeters);
    context.regionalTalusDepthMeters = std::max(0.0f, landform.regionalTalusDepthMeters);
    context.usedRegionalLandscapeSolver = landform.usedRegionalLandscapeSolver;
    context.hasAuthoritativeMesoscaleStratigraphy = landform.mesoscaleStratified.applied;

    const auto& ocean = materialSample.oceanSurfaceDecomposition;
    context.hasWater = ocean.hasWater;
    context.stillWaterReferenceElevationMeters = ocean.hasWater ? ocean.waterSurfaceReferenceElevationMeters : -1.0e6;
    context.waterSurfaceElevationMeters = context.stillWaterReferenceElevationMeters;
    context.dryBedAlbedoRgb = context.matteAlbedoRgb;
    if (!ocean.hasWater) {
        context.solidBedElevationMeters = sampledElevationMeters;
    } else {
        const double trueWaterDepthMeters =
            std::max(ocean.effectiveWaterDepthMeters,
                     ocean.waterSurfaceReferenceElevationMeters - ocean.solidBedElevationMeters);
        context.waterDepthMeters = std::max(0.0, trueWaterDepthMeters);
        context.seabedWetnessFraction = std::clamp(ocean.seabedWetnessFraction, 0.0f, 1.0f);
        context.dryBedAlbedoRgb = glm::dot(ocean.dryBedAlbedoRgb, ocean.dryBedAlbedoRgb) > 1.0e-12f
                                      ? ocean.dryBedAlbedoRgb
                                      : context.matteAlbedoRgb;
        if (ocean.seaIceBlendWeight >= volumetricConsolidatedSeaIceThreshold) {
            context.consolidatedSeaIce = true;
            context.planetaryConsolidatedSeaIce = true;
            context.seaIceBlendWeight = std::clamp(ocean.seaIceBlendWeight, 0.0f, 1.0f);
            context.solidBedElevationMeters = ocean.waterSurfaceReferenceElevationMeters +
                                              ocean.liquidWaveDisplacementMeters +
                                              std::max(0.0, ocean.seaIceFreeboardDeltaMeters);
            if (glm::dot(ocean.seaIceSurfaceAlbedoRgb, ocean.seaIceSurfaceAlbedoRgb) > 1.0e-12f) {
                context.matteAlbedoRgb = ocean.seaIceSurfaceAlbedoRgb;
            }
        } else {
            context.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
                ocean.solidBedElevationMeters, ocean.waterSurfaceReferenceElevationMeters);
            const glm::vec3 wettedRockAlbedoRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
                context.dryBedAlbedoRgb, static_cast<double>(context.seabedWetnessFraction));
            const float abyssalBlendWeight = static_cast<float>(simulation::math::evaluateSmoothStep(
                volumetricAbyssalSeabedBlendStartDepthMeters, volumetricOpaqueSeabedMaximumDepthMeters,
                context.waterDepthMeters));
            context.matteAlbedoRgb =
                glm::mix(wettedRockAlbedoRgb, volumetricDeepOceanAbyssalScatterRgb, abyssalBlendWeight);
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
    context.macroSlopeMagnitude = std::max<double>({0.0, static_cast<double>(context.processPoint.macroSlopeMagnitude),
                                                    static_cast<double>(landform.combinedSlopeMagnitude)});

    context.stratigraphyContext =
        surfaceExplorer::detail::stratigraphy::buildSedimentaryStratigraphyContext(context.processPoint);
    const double signedScarpPolarity = std::clamp<double>(context.processPoint.scarpPolarityCrossStrike, -1.0, 1.0);
    const double deformationTilt = 0.04 + 0.24 * context.brittleDamage +
                                   0.12 * static_cast<double>(context.regionalFaultFractureWeight) +
                                   0.14 * std::min(context.macroSlopeMagnitude, 1.0);
    context.beddingDipRadians = signedScarpPolarity * std::clamp(deformationTilt, 0.02, 0.48);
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
    const glm::dvec3 rawCrossStrike = glm::cross(worldStrikeUnit, directionUnit);
    const double crossStrikeLength = glm::length(rawCrossStrike);
    const glm::dvec3 crossStrikeUnit = crossStrikeLength > 1.0e-8 ? (rawCrossStrike / crossStrikeLength) : sphereNorth;
    const double slopeDeformation = simulation::math::evaluateSmoothStep(0.08, 0.65, context.macroSlopeMagnitude);
    const double tectonicDrive =
        std::clamp(0.55 * context.brittleDamage + 0.45 * static_cast<double>(context.regionalFaultFractureWeight) +
                       0.35 * slopeDeformation,
                   0.0, 1.0);
    const double foldEnvelope =
        tectonicDrive * (0.25 + 0.75 * context.stratigraphyContext.sedimentaryStratigraphyWeight);
    const detail::SphericalStrikeDipFoldOffsets structuralOffsets = detail::evaluateSphericalStrikeDipAndFoldOffsets(
        directionUnit, radiusMeters, worldStrikeUnit, crossStrikeUnit, context.beddingDipRadians, signedScarpPolarity,
        foldEnvelope, context.planetSeed);
    context.beddingDipOffsetMeters = structuralOffsets.beddingDipOffsetMeters;
    context.tectonicFoldWarpMeters = structuralOffsets.tectonicFoldWarpMeters;

    // Evaluate base planetary terrain archetype BEFORE live overlays so craters, fissures, coastal lava fronts, and
    // water drawdown preserve their authoritative overrides cleanly.
    detail::applyAuthoritativeArchetypeToVolumetricColumn(materialSample, directionUnit, radiusMeters,
                                                          sampledElevationMeters, sculptingLevelOfDetailWeight,
                                                          context);

    if (liveRelief != nullptr) {
        static_cast<void>(detail::applyVolumetricLiveReliefOverlaysToColumn(
            liveRelief, directionUnit, filterWidthMeters, includeDepositedVoxels, context, &context.dryBedAlbedoRgb));
        if (liveRelief->stratifiedContinuumCache && liveRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
            context.stratifiedContinuumTiles =
                liveRelief->stratifiedContinuumCache->collectResidentTilesCoveringDirection(directionUnit);
        }
    }
    return context;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
