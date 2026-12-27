#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct VolumetricRegionalRockCoupling {
    double alluvialBedrockRetention = 1.0;
    double cliffWeight = 0.0;
    double canyonSlopeDrive = 0.0;
    double exposedBedrockShare = 0.0;
    double faultSlopeExposure = 0.0;
    double regionalCliffAmplification = 0.78;
    double regionalResistanceBias = 0.0;
    double regionalTalusCover = 0.0;
    double regionalFaultWeight = 0.0;
    double regionalBedrockBoost = 0.0;
    double effectiveCaprockScaleMeters = volumetricMaximumCaprockProtrusionMeters;
};

struct VolumetricBedrockSculptingDrives {
    double compositionBias = 0.0;
    double cliffWeight = 0.0;
    double strataStrength = 0.0;
    double fractureActivity = 0.0;
    double talusWeight = 0.0;
};

// Shared regional-solver-to-volumetric rock coupling used identically by column preparation and vertical envelope
// bounds so valley-floor alluvium suppresses bedrock sculpting while canyon walls and fault zones scale cleanly.
[[nodiscard]] inline VolumetricRegionalRockCoupling evaluateVolumetricRegionalRockCoupling(
    const VolumetricTerrainColumnContext& column, double effectiveSlope) noexcept {
    const double valleyFloorFlatness = 1.0 - simulation::math::evaluateSmoothStep(0.18, 0.35, effectiveSlope);
    const double alluvialBedrockRetention =
        1.0 - simulation::math::evaluateSmoothStep(1.5, 8.0,
                                                   static_cast<double>(column.regionalSedimentAlluviumDepthMeters)) *
                  valleyFloorFlatness;
    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, effectiveSlope);
    const double regionalCanyonWeight = std::clamp<double>(column.regionalCanyonWallExposure, 0.0, 1.0);
    const double regionalBedrockBoost = std::clamp<double>(column.regionalExposedBedrockBoost, 0.0, 1.0);
    const double regionalFaultWeight = std::clamp<double>(column.regionalFaultFractureWeight, 0.0, 1.0);
    const double exposedBedrockShare = std::clamp(
        1.0 -
            simulation::math::evaluateSmoothStep(0.18, 0.65, static_cast<double>(column.layerStack.soilCoverFraction)) +
            0.55 * regionalBedrockBoost,
        0.0, 1.0);
    const double canyonSlopeDrive = std::max(
        cliffWeight, 0.85 * regionalCanyonWeight * simulation::math::evaluateSmoothStep(0.28, 0.55, effectiveSlope));
    const double faultSlopeExposure =
        regionalFaultWeight * simulation::math::evaluateSmoothStep(0.24, 0.52, effectiveSlope) * exposedBedrockShare;
    const double regionalCliffAmplification =
        std::clamp(0.78 + 0.30 * regionalCanyonWeight + 0.22 * regionalBedrockBoost, 0.78, 1.25);
    const double regionalResistanceBias =
        0.45 * (std::clamp<double>(column.regionalSedimentaryBedResistance, 0.0, 1.0) - 0.5);
    const double regionalTalusCover =
        simulation::math::evaluateSmoothStep(0.5, 12.0, static_cast<double>(column.regionalTalusDepthMeters));
    const double effectiveCaprockScaleMeters =
        std::min(regionalCliffAmplification * volumetricMaximumCaprockProtrusionMeters,
                 volumetricMaximumDynamicCaprockProtrusionMeters);
    return VolumetricRegionalRockCoupling{
        .alluvialBedrockRetention = alluvialBedrockRetention,
        .cliffWeight = cliffWeight,
        .canyonSlopeDrive = canyonSlopeDrive,
        .exposedBedrockShare = exposedBedrockShare,
        .faultSlopeExposure = faultSlopeExposure,
        .regionalCliffAmplification = regionalCliffAmplification,
        .regionalResistanceBias = regionalResistanceBias,
        .regionalTalusCover = regionalTalusCover,
        .regionalFaultWeight = regionalFaultWeight,
        .regionalBedrockBoost = regionalBedrockBoost,
        .effectiveCaprockScaleMeters = effectiveCaprockScaleMeters,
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
    const double sedimentaryDominance =
        0.04 + 0.96 * simulation::math::evaluateSmoothStep(0.18, 0.55,
                                                           column.stratigraphyContext.sedimentaryStratigraphyWeight);
    const double rockCompetence =
        std::max({column.stratigraphyContext.sedimentaryStratigraphyWeight, column.rockResistanceScale,
                  static_cast<double>(column.regionalSedimentaryBedResistance)});
    const double strataStrength =
        std::clamp((regional.canyonSlopeDrive + 0.16 * moderateOutcropWeight) * sculptingWeight *
                       regional.alluvialBedrockRetention * sedimentaryDominance * (0.45 + 0.55 * rockCompetence) *
                       regional.regionalCliffAmplification,
                   0.0, 1.25);

    const double crystallineFractureBoost =
        1.0 + 0.60 * (1.0 - std::clamp(column.stratigraphyContext.sedimentaryStratigraphyWeight, 0.0, 1.0));
    const double fractureSlopeGate =
        std::max(regional.canyonSlopeDrive + 0.10 * moderateOutcropWeight, 0.90 * regional.faultSlopeExposure);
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
        .cliffWeight = std::clamp(regional.canyonSlopeDrive * regional.alluvialBedrockRetention, 0.0, 1.0),
        .strataStrength = strataStrength,
        .fractureActivity = fractureActivity,
        .talusWeight = talusWeight,
    };
}

struct VolumetricColumnVerticalExtents {
    double undercutMeters = 0.35;
    double overhangAndCryosphereMeters = 0.35;
};

[[nodiscard]] inline VolumetricColumnVerticalExtents computeVolumetricColumnVerticalExtentsMeters(
    const VolumetricTerrainColumnContext& column) noexcept {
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
    const double lateralVerticalScale = std::min(slopeMagnitude, 2.5);
    const VolumetricBedrockSculptingDrives drives =
        computeVolumetricBedrockSculptingDrives(column, slopeMagnitude, activeWeight);
    const double negativeLateralMeters =
        std::min(drives.strataStrength * volumetricMaximumShaleRecessionMeters, volumetricMaximumShaleRecessionMeters);
    const double positiveLateralMeters = std::min(drives.strataStrength * volumetricMaximumCaprockProtrusionMeters,
                                                  volumetricMaximumDynamicCaprockProtrusionMeters);
    const double crackDepthMeters = std::min(column.soilThicknessMeters * 1.15, 1.60);
    const double bedrockRecessMeters =
        negativeLateralMeters * lateralVerticalScale +
        drives.fractureActivity * volumetricMaximumFractureCarveDepthMeters * inverseCosineSlope;
    const double overhangReachMeters = positiveLateralMeters * lateralVerticalScale;
    const double talusReachMeters =
        drives.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters) * inverseCosineSlope;
    const double cryosphereReachMeters =
        activeWeight * (column.snowBlanketThicknessMeters + column.glacialBlueIceThicknessMeters);
    return VolumetricColumnVerticalExtents{
        .undercutMeters = std::min(volumetricMaximumUndercutMarginMeters,
                                   0.50 + std::max(bedrockRecessMeters, activeWeight * crackDepthMeters)),
        .overhangAndCryosphereMeters = std::min(volumetricMaximumOverhangAndSnowMarginMeters,
                                                0.50 + overhangReachMeters + talusReachMeters + cryosphereReachMeters),
    };
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
