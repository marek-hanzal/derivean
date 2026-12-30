#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "math/fn/Smoothstep.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"
#include "terrain-archetypes/fn/InternalDirectLiveReliefDeltas.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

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
    const surfaceExplorer::SurfaceRelief* liveRelief, bool includeDepositedVoxels,
    terrainArchetypes::DirectColumnTriangleCache* triangleCache) noexcept {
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
    context.chartEastUnit = explorer.east;
    context.chartSouthUnit = explorer.south;
    context.planetFixedSurfaceMeters = directionUnit * radiusMeters;

    // Sample raw SCVT WorldArchetypeContext directly and apply non-water/ambient live flow deltas on dry/molten
    // columns so Band A evaluates MoltenSilicateOcean at the exact live cooled temperature matching Band B without
    // double-applying bolide/seismic ledgers or disturbing submerged coastal water overlays.
    const core::Vector3Double directionUnitCore{directionUnit.x, directionUnit.y, directionUnit.z};
    terrainArchetypes::DirectDelaunayLocationResult directLocated{};
    terrainArchetypes::WorldArchetypeContext archetypeContext =
        terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            planetary, directionUnitCore, radiusMeters, triangleHintInOut, singleTriangleRegion, regionalImpactCraters,
            nullptr, {}, triangleCache, &directLocated);
    bool appliedDirectNonWaterFlowToArchetype = false;
    if (liveRelief != nullptr && liveRelief->localFlow &&
        surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) && !archetypeContext.hasWater &&
        (liveRelief->localFlow->useUniformAmbientShaderCooling ||
         liveRelief->localFlow->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water)) {
        terrainArchetypes::detail::applyDirectLocalSurfaceFlowDeltas(
            *liveRelief->localFlow, directionUnit, archetypeContext.solidSeabedElevationMeters, archetypeContext);
        archetypeContext.elevationMeters = archetypeContext.solidSeabedElevationMeters;
        archetypeContext.worldPositionMeters =
            core::scaleVector(archetypeContext.unitDirection,
                              archetypeContext.planetRadiusMeters + archetypeContext.solidSeabedElevationMeters);
        appliedDirectNonWaterFlowToArchetype =
            !liveRelief->localFlow->ambientOnly &&
            liveRelief->localFlow->fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water;
    }

    surfaceExplorer::SurfaceProcessPointSample processPoint{};
    if (planetary.processFields.valid && planetary.processFields.columnCount() == planetary.grid->totalCellCount &&
        directLocated.valid) {
        const bool reuseSingleTriangleProcessCorners = singleTriangleRegion != nullptr && singleTriangleRegion->valid &&
                                                       singleTriangleRegion->hasProcessSamples &&
                                                       triangleHintInOut == singleTriangleRegion->triangleIndex;
        if (reuseSingleTriangleProcessCorners) {
            const auto& directions = planetary.grid->cellDirections;
            std::array<glm::dvec3, 3U> cornerDirections{};
            bool allDirectionsValid = true;
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const std::uint32_t cellIndex = directLocated.vertexCellIndices[cornerSlot];
                if (cellIndex >= directions.size()) {
                    allDirectionsValid = false;
                    break;
                }
                cornerDirections[cornerSlot] = {directions[cellIndex].coordinateX, directions[cellIndex].coordinateY,
                                                directions[cellIndex].coordinateZ};
            }
            processPoint = surfaceExplorer::interpolateSurfaceProcessCornerSamples(
                singleTriangleRegion->vertexProcessSamples, directLocated.barycentricWeights, true,
                allDirectionsValid ? &cornerDirections : nullptr, allDirectionsValid ? &directionUnit : nullptr);
        } else {
            processPoint = surfaceExplorer::interpolateSurfaceProcessPoint(
                planetary.processFields, planetary.cellPlasticDamages, directLocated.vertexCellIndices,
                directLocated.barycentricWeights, true, planetary.grid->cellDirections, &directionUnit);
        }
    }

    context.surfaceTemperatureKelvin = static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
    context.matteAlbedoRgb = terrainArchetypes::fallbackLinearAlbedoRgb;
    context.opticalProperties.roughness = terrainArchetypes::fallbackSurfaceRoughness;
    context.dryBedAlbedoRgb = context.matteAlbedoRgb;

    context.hasWater = archetypeContext.hasWater;
    context.stillWaterReferenceElevationMeters =
        archetypeContext.hasWater ? archetypeContext.waterSurfaceReferenceElevationMeters : -1.0e6;
    context.waterSurfaceElevationMeters = context.stillWaterReferenceElevationMeters;
    if (!archetypeContext.hasWater) {
        context.solidBedElevationMeters = archetypeContext.solidSeabedElevationMeters;
    } else {
        context.waterDepthMeters = std::max(0.0, archetypeContext.waterDepthMeters);
        context.seabedWetnessFraction = 1.0f;
        if (archetypeContext.seaIceBlendWeight >= volumetricConsolidatedSeaIceThreshold) {
            context.consolidatedSeaIce = true;
            context.planetaryConsolidatedSeaIce = true;
            context.seaIceBlendWeight = std::clamp(archetypeContext.seaIceBlendWeight, 0.0f, 1.0f);
            context.solidBedElevationMeters = archetypeContext.waterSurfaceReferenceElevationMeters +
                                              std::max(0.0, archetypeContext.seaIceFreeboardDeltaMeters);
            context.matteAlbedoRgb =
                surfaceExplorer::evaluateSeaIceTopAlbedoRgb(archetypeContext.surfaceTemperatureKelvin);
        } else {
            context.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
                archetypeContext.solidSeabedElevationMeters, archetypeContext.waterSurfaceReferenceElevationMeters);
        }
    }

    const double moltenTemperatureGate = simulation::math::evaluateSmoothStep(
        volumetricMoltenTemperatureLowerKelvin, volumetricMoltenTemperatureUpperKelvin,
        archetypeContext.surfaceTemperatureKelvin);
    const double moltenLiquidGate =
        simulation::math::evaluateSmoothStep(volumetricMoltenLiquidLowerFraction, volumetricMoltenLiquidUpperFraction,
                                             archetypeContext.surfaceLiquidFraction);
    const double moltenActivity = std::max(moltenTemperatureGate, moltenLiquidGate);
    context.moltenSuppressionWeight = (planetary.hasAuthoritativeMoltenSurface || moltenActivity > 0.0)
                                          ? (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.45, moltenActivity))
                                          : 1.0;
    context.hasAuthoritativeMoltenSurface =
        (planetary.hasAuthoritativeMoltenSurface && moltenActivity > 0.05) || context.moltenSuppressionWeight < 0.5;

    context.brittleDamage = std::clamp(archetypeContext.brittleDamage, 0.0, 1.0);
    context.macroSlopeMagnitude =
        std::max({0.0, archetypeContext.localSlopeGradient, static_cast<double>(processPoint.macroSlopeMagnitude)});

    context.stratigraphyContext =
        surfaceExplorer::detail::stratigraphy::buildSedimentaryStratigraphyContext(processPoint);
    const double signedScarpPolarity = std::clamp<double>(processPoint.scarpPolarityCrossStrike, -1.0, 1.0);
    const double deformationTilt =
        0.04 + 0.24 * context.brittleDamage + 0.14 * std::min(context.macroSlopeMagnitude, 1.0);
    const double beddingDipRadians = signedScarpPolarity * std::clamp(deformationTilt, 0.02, 0.48);
    const double competentShare =
        std::clamp(context.stratigraphyContext.sandstoneShare + context.stratigraphyContext.carbonateShare, 0.0, 1.0);
    context.rockResistanceScale =
        std::clamp(0.35 + 0.45 * competentShare + 0.20 * static_cast<double>(processPoint.felsicSilicateFraction) -
                       0.25 * context.stratigraphyContext.shaleShare,
                   0.15, 0.95);

    context.soilThicknessMeters =
        (context.hasWater || context.hasAuthoritativeMoltenSurface)
            ? 0.0
            : std::clamp(archetypeContext.soilThicknessMeters, 0.0, volumetricMaximumClaySoilThicknessMeters);

    const bool cryosphereThermallyAllowed =
        !context.hasWater && !context.hasAuthoritativeMoltenSurface &&
        archetypeContext.surfaceTemperatureKelvin <= volumetricCryosphereWarmCutoffKelvin;
    if (cryosphereThermallyAllowed) {
        const double snowFraction =
            std::clamp(std::max<double>(archetypeContext.snowMassKilogramsPerSquareMeter /
                                            (terrainArchetypes::snowCapFullOpticalThicknessMeters *
                                             terrainArchetypes::snowPackBulkDensityKilogramsPerCubicMeter),
                                        processPoint.equilibriumSnowIceFraction),
                       0.0, 1.0);
        if (snowFraction > 0.04) {
            context.snowBlanketThicknessMeters =
                volumetricSnowMinimumThicknessMeters +
                (volumetricSnowMaximumThicknessMeters - volumetricSnowMinimumThicknessMeters) * snowFraction;
        }
        const double glacierFraction = std::clamp<double>(processPoint.equilibriumGlacierFraction, 0.0, 1.0);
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
    const double rawStrikeEast = static_cast<double>(processPoint.principalStrikeEast);
    const double rawStrikeNorth = static_cast<double>(processPoint.principalStrikeNorth);
    const double rawStrikeLength = std::hypot(rawStrikeEast, rawStrikeNorth);
    const glm::dvec3 worldStrikeUnit =
        (std::isfinite(rawStrikeLength) && rawStrikeLength > 1.0e-8)
            ? ((rawStrikeEast * sphereEast + rawStrikeNorth * sphereNorth) / rawStrikeLength)
            : sphereEast;
    const glm::dvec3 rawCrossStrike = glm::cross(worldStrikeUnit, directionUnit);
    const double crossStrikeLength = glm::length(rawCrossStrike);
    const glm::dvec3 crossStrikeUnit = crossStrikeLength > 1.0e-8 ? (rawCrossStrike / crossStrikeLength) : sphereNorth;
    const double slopeDeformation = simulation::math::evaluateSmoothStep(0.08, 0.65, context.macroSlopeMagnitude);
    const double tectonicDrive = std::clamp(0.55 * context.brittleDamage + 0.35 * slopeDeformation, 0.0, 1.0);
    const double foldEnvelope =
        tectonicDrive * (0.25 + 0.75 * context.stratigraphyContext.sedimentaryStratigraphyWeight);
    const detail::SphericalStrikeDipFoldOffsets structuralOffsets = detail::evaluateSphericalStrikeDipAndFoldOffsets(
        directionUnit, radiusMeters, worldStrikeUnit, crossStrikeUnit, beddingDipRadians, signedScarpPolarity,
        foldEnvelope, context.planetSeed);
    context.beddingDipOffsetMeters = structuralOffsets.beddingDipOffsetMeters;
    context.tectonicFoldWarpMeters = structuralOffsets.tectonicFoldWarpMeters;

    // Evaluate base planetary terrain archetype BEFORE live overlays so craters, fissures, coastal lava fronts, and
    // water drawdown preserve their authoritative overrides cleanly.
    detail::applyAuthoritativeArchetypeToVolumetricColumn(archetypeContext, sculptingLevelOfDetailWeight, context);

    if (liveRelief != nullptr) {
        const bool skipDuplicateMoltenLocalFlow =
            appliedDirectNonWaterFlowToArchetype && !context.isArchetypeFallbackGrey &&
            context.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean;
        static_cast<void>(detail::applyVolumetricLiveReliefOverlaysToColumn(
            liveRelief, directionUnit, filterWidthMeters, includeDepositedVoxels, context, &context.dryBedAlbedoRgb,
            true, false, !skipDuplicateMoltenLocalFlow));
        if (liveRelief->stratifiedContinuumCache && liveRelief->stratifiedContinuumCache->hasAnyResidentActiveTile()) {
            context.stratifiedContinuumTiles =
                liveRelief->stratifiedContinuumCache->collectResidentTilesCoveringDirection(directionUnit);
        }
    }
    return context;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
