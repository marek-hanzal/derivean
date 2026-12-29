#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct VolumetricRegionalRockCoupling {
    double alluvialBedrockRetention = 1.0;
    double cliffWeight = 0.0;
    double slopeExposureDrive = 0.0;
    double exposedBedrockShare = 0.0;
    double faultSlopeExposure = 0.0;
    double regionalResistanceBias = 0.0;
    double regionalTalusCover = 0.0;
    double regionalFaultWeight = 0.0;
    double regionalBedrockBoost = 0.0;
};

struct VolumetricBedrockSculptingDrives {
    double compositionBias = 0.0;
    double cliffWeight = 0.0;
    double bedResistance = 0.5;
    double fractureActivity = 0.0;
    double talusWeight = 0.0;
};

// Shared regional-solver-to-volumetric rock coupling used identically by column preparation and vertical envelope
// bounds so valley-floor alluvium suppresses bedrock carving while steep exposed walls and fracture zones scale
// cleanly.
[[nodiscard]] inline VolumetricRegionalRockCoupling evaluateVolumetricRegionalRockCoupling(
    const VolumetricTerrainColumnContext& column, double effectiveSlope) noexcept {
    const double valleyFloorFlatness = 1.0 - simulation::math::evaluateSmoothStep(0.18, 0.35, effectiveSlope);
    const double alluvialBedrockRetention =
        1.0 - simulation::math::evaluateSmoothStep(1.5, 8.0,
                                                   static_cast<double>(column.regionalSedimentAlluviumDepthMeters)) *
                  valleyFloorFlatness;
    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, effectiveSlope);
    const double regionalWallWeight = std::clamp<double>(column.regionalCanyonWallExposure, 0.0, 1.0);
    const double regionalBedrockBoost = std::clamp<double>(column.regionalExposedBedrockBoost, 0.0, 1.0);
    const double regionalFaultWeight = std::clamp<double>(column.regionalFaultFractureWeight, 0.0, 1.0);
    const double exposedBedrockShare = std::clamp(
        1.0 -
            simulation::math::evaluateSmoothStep(0.18, 0.65, static_cast<double>(column.layerStack.soilCoverFraction)) +
            0.55 * regionalBedrockBoost,
        0.0, 1.0);
    const double slopeExposureDrive = std::max(
        cliffWeight, 0.85 * regionalWallWeight * simulation::math::evaluateSmoothStep(0.28, 0.55, effectiveSlope));
    const double faultSlopeExposure =
        regionalFaultWeight * simulation::math::evaluateSmoothStep(0.24, 0.52, effectiveSlope) * exposedBedrockShare;
    const double regionalResistanceBias =
        0.45 * (std::clamp<double>(column.regionalSedimentaryBedResistance, 0.0, 1.0) - 0.5);
    const double regionalTalusCover =
        simulation::math::evaluateSmoothStep(0.5, 12.0, static_cast<double>(column.regionalTalusDepthMeters));
    return VolumetricRegionalRockCoupling{
        .alluvialBedrockRetention = alluvialBedrockRetention,
        .cliffWeight = cliffWeight,
        .slopeExposureDrive = slopeExposureDrive,
        .exposedBedrockShare = exposedBedrockShare,
        .faultSlopeExposure = faultSlopeExposure,
        .regionalResistanceBias = regionalResistanceBias,
        .regionalTalusCover = regionalTalusCover,
        .regionalFaultWeight = regionalFaultWeight,
        .regionalBedrockBoost = regionalBedrockBoost,
    };
}

[[nodiscard]] inline VolumetricBedrockSculptingDrives computeVolumetricBedrockSculptingDrives(
    const VolumetricTerrainColumnContext& column, double horizontalSlope, double sculptingWeight) noexcept {
    const double effectiveSlope = std::max(horizontalSlope, column.macroSlopeMagnitude);
    const VolumetricRegionalRockCoupling regional = evaluateVolumetricRegionalRockCoupling(column, effectiveSlope);
    const double compositionBias =
        std::clamp(0.18 * (column.stratigraphyContext.sandstoneShare +
                           0.85 * column.stratigraphyContext.carbonateShare - column.stratigraphyContext.shaleShare) +
                       regional.regionalResistanceBias,
                   -0.45, 0.45);
    const double moderateOutcropWeight =
        simulation::math::evaluateSmoothStep(volumetricBedrockOutcropLowerSlope, volumetricBedrockOutcropUpperSlope,
                                             effectiveSlope) *
        regional.exposedBedrockShare * (1.0 - regional.cliffWeight);
    const double bedResistance =
        std::clamp(column.usedRegionalLandscapeSolver ? static_cast<double>(column.regionalSedimentaryBedResistance)
                                                      : column.rockResistanceScale,
                   0.0, 1.0);

    const double crystallineFractureBoost =
        1.0 + 0.60 * (1.0 - std::clamp(column.stratigraphyContext.sedimentaryStratigraphyWeight, 0.0, 1.0));
    const double fractureSlopeGate =
        std::max(regional.slopeExposureDrive + 0.10 * moderateOutcropWeight, 0.90 * regional.faultSlopeExposure);
    const double fractureDamageDrive =
        std::clamp(0.14 + 0.56 * column.brittleDamage + 0.75 * regional.regionalFaultWeight, 0.0, 1.0);
    const double soilFractureShield = 1.0 - 0.65 * static_cast<double>(column.layerStack.soilCoverFraction) *
                                                (1.0 - 0.50 * regional.regionalBedrockBoost);
    const double fractureActivity = std::clamp(fractureSlopeGate * sculptingWeight * regional.alluvialBedrockRetention *
                                                   crystallineFractureBoost * fractureDamageDrive * soilFractureShield,
                                               0.0, 1.0);

    const double talusSlopeWindow =
        simulation::math::evaluateSmoothStep(0.36, volumetricTalusReposeLowerGradient, horizontalSlope) *
        (1.0 - simulation::math::evaluateSmoothStep(volumetricTalusReposeUpperGradient, 1.18, horizontalSlope));
    const double combinedTalusCover =
        std::max(static_cast<double>(column.layerStack.talusScreeCoverFraction), regional.regionalTalusCover);
    const double talusWeight =
        std::clamp(combinedTalusCover * (0.35 + 0.65 * talusSlopeWindow) * sculptingWeight, 0.0, 1.0);

    return VolumetricBedrockSculptingDrives{
        .compositionBias = compositionBias,
        .cliffWeight = std::clamp(regional.slopeExposureDrive * regional.alluvialBedrockRetention, 0.0, 1.0),
        .bedResistance = bedResistance,
        .fractureActivity = fractureActivity,
        .talusWeight = talusWeight,
    };
}

struct VolumetricColumnVerticalExtents {
    double undercutMeters = 0.35;
    double overhangAndCryosphereMeters = 0.35;
};

[[nodiscard]] inline double computeLandArchetypeVerticalWindowCeilingMeters(
    terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    switch (identifier) {
    case terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt:
        return 4.6;
    case terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision:
        return 11.0;
    case terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough:
        return 9.0;
    case terrainArchetypes::ArchetypeIdentifier::JointedArenitePillarField:
        return 14.5;
    case terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace:
        return 9.0;
    case terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor:
        return 8.0;
    case terrainArchetypes::ArchetypeIdentifier::BolideImpactField:
        return 8.5;
    default:
        return 16.0;
    }
}

[[nodiscard]] inline VolumetricColumnVerticalExtents computeVolumetricColumnVerticalExtentsMeters(
    const VolumetricTerrainColumnContext& column) noexcept {
    if (column.hasGeologicalStackRecipe && column.geologicalStackRecipeWeight > 1.0e-5f &&
        !column.overriddenByLiveSurfaceEdit && !column.hasAuthoritativeMoltenSurface) {
        const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
        const double slopeMagnitude = std::max(horizontalSlope, column.macroSlopeMagnitude);
        const double cosineSlope = 1.0 / std::sqrt(1.0 + slopeMagnitude * slopeMagnitude);
        const GeologicalStackVerticalExtent stackExtent = computeGeologicalVolumeStackVerticalExtentMeters(
            column.geologicalStackRecipe, column.voxelFilterWidthMeters, cosineSlope, column.solidBedElevationMeters,
            column.archetypeWorldContext.elevationMeters);
        return VolumetricColumnVerticalExtents{
            .undercutMeters = stackExtent.undercutMeters,
            .overhangAndCryosphereMeters = stackExtent.overhangMeters,
        };
    }
    if (!column.overriddenByLiveSurfaceEdit && !column.isArchetypeFallbackGrey &&
        column.primaryArchetype != terrainArchetypes::ArchetypeIdentifier::Fallback &&
        column.primaryArchetype != terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean &&
        column.primaryArchetype != terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean) {
        const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
        const double slopeMagnitude = std::max(horizontalSlope, column.macroSlopeMagnitude);
        const double cosineSlope = 1.0 / std::sqrt(1.0 + slopeMagnitude * slopeMagnitude);
        const double inverseCosineSlope = 1.0 / std::max(cosineSlope, 0.25);
        const double detailReachMeters =
            std::min(std::max(0.0, static_cast<double>(column.archetypeThreeDimensionalDetailAmplitudeMeters)) *
                         inverseCosineSlope,
                     computeLandArchetypeVerticalWindowCeilingMeters(column.primaryArchetype));
        return VolumetricColumnVerticalExtents{
            .undercutMeters = 0.50 + detailReachMeters,
            .overhangAndCryosphereMeters = 0.50 + detailReachMeters,
        };
    }
    const double activeWeight =
        column.overriddenByLiveSurfaceEdit
            ? 0.0
            : std::clamp(column.sculptingLevelOfDetailWeight * column.moltenSuppressionWeight, 0.0, 1.0);
    if (activeWeight <= 1.0e-5) {
        return {};
    }
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    const double slopeMagnitude = std::max(horizontalSlope, column.macroSlopeMagnitude);
    const double cosineSlope = 1.0 / std::sqrt(1.0 + slopeMagnitude * slopeMagnitude);
    const double inverseCosineSlope = 1.0 / std::max(cosineSlope, 0.25);
    const VolumetricBedrockSculptingDrives drives =
        computeVolumetricBedrockSculptingDrives(column, slopeMagnitude, activeWeight);
    const double talusReachMeters =
        drives.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters) * inverseCosineSlope;
    const double cryosphereReachMeters =
        activeWeight * (column.snowBlanketThicknessMeters + column.glacialBlueIceThicknessMeters);
    return VolumetricColumnVerticalExtents{
        .undercutMeters = std::min(volumetricMaximumUndercutMarginMeters, 0.50),
        .overhangAndCryosphereMeters =
            std::min(volumetricMaximumOverhangAndSnowMarginMeters, 0.50 + talusReachMeters + cryosphereReachMeters),
    };
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
