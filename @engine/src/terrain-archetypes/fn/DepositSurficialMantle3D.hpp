#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes {
namespace detail {

inline void blendSurficialMantleLayer(double coverWeight, std::uint8_t layerDepositKind, std::uint8_t layerMatterClass,
                                      const glm::vec3& layerAlbedoRgb, float layerRoughness,
                                      GeologicalFieldSample& sampleInOut) noexcept {
    if (!(coverWeight > 1.0e-4)) {
        return;
    }
    const float clampedWeight = static_cast<float>(std::clamp(coverWeight, 0.0, 1.0));
    sampleInOut.mantleCoverWeight = std::max(sampleInOut.mantleCoverWeight, clampedWeight);
    if (coverWeight > 0.35) {
        sampleInOut.surficialDepositKind = layerDepositKind;
        sampleInOut.secondaryMatterClass = sampleInOut.primaryMatterClass;
        sampleInOut.primaryMatterClass = layerMatterClass;
        sampleInOut.secondaryMatterBlend = std::clamp(1.0f - clampedWeight, 0.0f, 1.0f);
    }
    sampleInOut.linearAlbedoRgb = glm::mix(sampleInOut.linearAlbedoRgb, layerAlbedoRgb, clampedWeight);
    sampleInOut.roughness = std::lerp(sampleInOut.roughness, layerRoughness, clampedWeight);
}

[[nodiscard]] inline double applySurfaceMantleCapLayer(double rawThicknessMeters, double fullOpticalThicknessMeters,
                                                       double outerBandMeters, std::uint8_t layerDepositKind,
                                                       std::uint8_t layerMatterClass, const glm::vec3& layerAlbedoRgb,
                                                       float layerRoughness, GeologicalFieldSample& sampleInOut,
                                                       bool computeOptics) noexcept {
    if (!(rawThicknessMeters > 1.0e-4)) {
        return 0.0;
    }
    const double previousSignedDistanceMeters = sampleInOut.signedDistanceMeters;
    const double surfaceBandGate =
        1.0 - evaluateHermiteSmoothStep(rawThicknessMeters + 0.40, rawThicknessMeters + outerBandMeters,
                                        std::abs(previousSignedDistanceMeters));
    const double effectiveDeltaMeters = rawThicknessMeters * surfaceBandGate;
    sampleInOut.signedDistanceMeters -= effectiveDeltaMeters;
    if (!computeOptics) {
        return 0.0;
    }
    const double opticalDepthMask =
        evaluateHermiteSmoothStep(-(rawThicknessMeters + 0.35), -0.05, previousSignedDistanceMeters);
    const double coverWeight =
        evaluateHermiteSmoothStep(0.02, fullOpticalThicknessMeters, effectiveDeltaMeters) * opticalDepthMask;
    blendSurficialMantleLayer(coverWeight, layerDepositKind, layerMatterClass, layerAlbedoRgb, layerRoughness,
                              sampleInOut);
    return coverWeight;
}

} // namespace detail

// Pass 5: Deposits genuine 3D surficial layers directly over carved, fractured bedrock:
//   5a. ~35 deg gravitational talus scree cones beneath steep scarps (Carson & Kirkby 1972; Selby 1993).
//   5b. 3D SurfaceMantleCap soil/humus with root-bound overhanging turf lip (Roering, Kirchner & Dietrich 1999).
//   5c. Sub-freezing leeward & bench snow mantle (Wiscombe & Warren 1980; Jennings et al. 2018; docs/credits.md).
inline void depositSurficialMantle3D(const core::Vector3Double& worldPositionMeters, double bedrockSignedDistanceMeters,
                                     const core::Vector3Double& baseGradientUnit,
                                     const StratigraphicHorizonSample& horizonSample, float fractureProximity,
                                     const PreparedGeologicalColumnStack& preparedColumn,
                                     const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext,
                                     GeologicalFieldSample& sampleInOut, bool computeOptics = true) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    const core::Vector3Double safeGradientUnit = detail::sanitizeUnitDirectionVector(baseGradientUnit);
    const double upwardNormalComponent =
        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
    const double horizontalNormalComponent =
        std::sqrt(std::max(0.0, 1.0 - upwardNormalComponent * upwardNormalComponent));
    const double localMacroSlope =
        upwardNormalComponent > 1.0e-4 ? (horizontalNormalComponent / upwardNormalComponent) : 100.0;

    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const double relativeElevationMeters =
        (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;

    sampleInOut.signedDistanceMeters = detail::sanitizeFiniteDouble(bedrockSignedDistanceMeters, 0.0);
    sampleInOut.mantleCoverWeight = 0.0f;
    sampleInOut.surficialDepositKind = surficialDepositKindNone;
    sampleInOut.primaryMatterClass = horizonSample.primaryMatterClass;
    sampleInOut.secondaryMatterClass = horizonSample.secondaryMatterClass;
    sampleInOut.secondaryMatterBlend = horizonSample.secondaryMatterBlend;
    sampleInOut.linearAlbedoRgb = horizonSample.linearAlbedoRgb;
    sampleInOut.roughness = horizonSample.roughness;

    // 5a. Exact unit-gradient ~35 deg angle-of-repose 3D talus scree wedge beneath steep cliff faces.
    const double talusThicknessBudgetMeters = detail::sanitizeNonNegativeDouble(recipe.talusDepositThicknessMeters);
    const double reposeAngleRadians = std::clamp(detail::sanitizeFiniteDouble(recipe.talusReposeAngleDegrees,
                                                                              geologicalStackDefaultTalusReposeDegrees),
                                                 20.0, 48.0) *
                                      degreesToRadians;
    const double sineRepose = std::sin(reposeAngleRadians);
    const double cosineRepose = std::cos(reposeAngleRadians);
    const double reposeSlopeTangent = sineRepose / std::max(cosineRepose, 1.0e-6);

    if (talusThicknessBudgetMeters > 1.0e-4 && localMacroSlope > reposeSlopeTangent &&
        horizontalNormalComponent > sineRepose + 1.0e-4) {
        const double cliffSteepnessGate =
            detail::evaluateHermiteSmoothStep(reposeSlopeTangent, 1.45 * reposeSlopeTangent, localMacroSlope);
        const double clastSupplyFactor =
            0.85 + 0.30 * std::max(detail::sanitizeClampedUnitDouble(preparedColumn.effectiveBrittleDamage),
                                   static_cast<double>(fractureProximity));
        // Coalescing talus cones vary along strike while preserving exact repose angle down the fall-line.
        const double strikeMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.strikeAxisUnit);
        const double conePhase =
            2.0 * std::numbers::pi *
            detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x54414C555335ULL));
        const double effectiveTalusThicknessMeters = talusThicknessBudgetMeters * cliffSteepnessGate *
                                                     clastSupplyFactor *
                                                     (0.88 + 0.12 * std::sin(0.24 * strikeMeters + conePhase));

        if (effectiveTalusThicknessMeters > 1.0e-4) {
            const double sineAngleDifference =
                horizontalNormalComponent * cosineRepose - upwardNormalComponent * sineRepose;
            const double inverseHorizontalComponent = 1.0 / horizontalNormalComponent;
            const double reposePlaneSignedDistanceMeters =
                (sineRepose * inverseHorizontalComponent) * sampleInOut.signedDistanceMeters +
                (sineAngleDifference * inverseHorizontalComponent) * relativeElevationMeters -
                0.20 * effectiveTalusThicknessMeters;
            const double cappedTalusSignedDistanceMeters = std::max(
                reposePlaneSignedDistanceMeters, sampleInOut.signedDistanceMeters - effectiveTalusThicknessMeters);
            const double unionSignedDistanceMeters = detail::evaluatePolynomialSmoothMinimum(
                sampleInOut.signedDistanceMeters, cappedTalusSignedDistanceMeters, 0.18);
            const double talusAdditionMeters =
                std::max(0.0, sampleInOut.signedDistanceMeters - unionSignedDistanceMeters);
            if (talusAdditionMeters > 1.0e-4) {
                sampleInOut.signedDistanceMeters = unionSignedDistanceMeters;
                if (computeOptics) {
                    const double talusWeight = detail::evaluateHermiteSmoothStep(
                        0.02, std::max(0.25, 0.45 * effectiveTalusThicknessMeters), talusAdditionMeters);
                    detail::blendSurficialMantleLayer(talusWeight, surficialDepositKindTalus,
                                                      surfaceVolumetricTerrain::volumetricMatterTalusScree,
                                                      glm::mix(horizonSample.linearAlbedoRgb * 0.86f,
                                                               surfaceExplorer::weatheredMaficRegolithAlbedoRgb, 0.25f),
                                                      0.90f, sampleInOut);
                }
            }
        }
    }

    // 5b. 3D SurfaceMantleCap soil/humus blanket + root-bound overhanging turf lip on weathered moderate slopes.
    const double soilRecipeCapMeters = detail::sanitizeNonNegativeDouble(recipe.soilMantleCapThicknessMeters);
    const double temperatureKelvin = preparedColumn.surfaceTemperatureKelvin;
    if (soilRecipeCapMeters > 1.0e-4 && preparedColumn.soilThicknessMeters > 0.01 &&
        temperatureKelvin >= geologicalStackSoilThermalLowerKelvin &&
        temperatureKelvin <= geologicalStackSoilThermalUpperKelvin) {
        const double soilSlopeRetention = 1.0 - detail::evaluateHermiteSmoothStep(0.35, 0.78, localMacroSlope);
        const double soilMoistureSupply =
            detail::evaluateHermiteSmoothStep(0.01, 0.30, preparedColumn.soilThicknessMeters) *
            (0.45 + 0.55 * detail::sanitizeClampedUnitDouble(preparedColumn.poreMoistureFraction));
        const double baseSoilThicknessMeters =
            std::min(soilRecipeCapMeters, preparedColumn.soilThicknessMeters) * soilSlopeRetention * soilMoistureSupply;
        const double lipMarginGate = detail::evaluateHermiteSmoothStep(0.18, 0.42, localMacroSlope) *
                                     (1.0 - detail::evaluateHermiteSmoothStep(0.58, 0.80, localMacroSlope));
        const double lipVerticalWindow =
            1.0 - detail::evaluateHermiteSmoothStep(0.05, std::max(0.35, baseSoilThicknessMeters + 0.25),
                                                    std::abs(sampleInOut.signedDistanceMeters));
        const double turfLipOverhangMeters =
            detail::sanitizeNonNegativeDouble(recipe.soilMantleLipOverhangMeters) * lipMarginGate * lipVerticalWindow *
            std::max(preparedColumn.vegetationCoverFactor, 0.50 * preparedColumn.poreMoistureFraction) *
            detail::evaluateThreeDimensionalLodGate(lodContext);
        const float floraWeight = static_cast<float>(std::clamp(preparedColumn.vegetationCoverFactor, 0.0, 1.0));
        const std::uint8_t soilMatterClass = preparedColumn.vegetationCoverFactor > 0.35
                                                 ? surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss
                                                 : surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
        (void)detail::applySurfaceMantleCapLayer(
            baseSoilThicknessMeters + turfLipOverhangMeters, 0.18, 2.5, surficialDepositKindSoilMantle, soilMatterClass,
            glm::mix(surfaceExplorer::organicHumusSoilAlbedoRgb, surfaceExplorer::humidMeadowGrassAlbedoRgb,
                     floraWeight),
            std::lerp(surfaceExplorer::organicHumusSoilRoughness, surfaceExplorer::vegetationGroundcoverRoughness,
                      floraWeight),
            sampleInOut, computeOptics);
    }

    // 5c. Leeward & sheltered-ledge snow mantle (strictly zero at or above snowFreezingUpperTemperatureKelvin).
    double snowCoverWeight = 0.0;
    const double snowRecipeCapMeters = detail::sanitizeNonNegativeDouble(recipe.snowAccumulationThicknessMeters);
    if (snowRecipeCapMeters > 1.0e-4 && preparedColumn.snowThicknessMeters > 1.0e-4 &&
        temperatureKelvin < snowFreezingUpperTemperatureKelvin) {
        const double thermalRetention =
            1.0 - detail::evaluateHermiteSmoothStep(snowFreezingFullTemperatureKelvin,
                                                    snowFreezingUpperTemperatureKelvin, temperatureKelvin);
        const double slopeRetention =
            1.0 - detail::evaluateHermiteSmoothStep(snowCapSheddingSlopeLowerGradient,
                                                    snowCapSheddingSlopeUpperGradient, localMacroSlope);
        const double hardLedgeShelter =
            detail::evaluateHermiteSmoothStep(geologicalStackHardBedHardnessThreshold, 0.88,
                                              static_cast<double>(horizonSample.layerHardness)) *
            detail::evaluateHermiteSmoothStep(0.35, 0.70, upwardNormalComponent);
        const double windLeewardFactor =
            1.0 +
            0.35 * detail::sanitizeClampedUnitDouble(preparedColumn.windAnisotropyStrength) *
                std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.prevailingWindAxisUnit), -1.0, 1.0);
        const double driftNoise = detail::evaluateSmoothLatticeNoiseSigned(
            worldPositionMeters, 16.0, preparedColumn.planetSeed ^ 0x534E4F574452ULL);
        const double rawSnowMeters = std::min(snowRecipeCapMeters, preparedColumn.snowThicknessMeters) *
                                     thermalRetention *
                                     std::clamp(std::max(slopeRetention, 0.45 * hardLedgeShelter) *
                                                    (0.70 + 0.30 * driftNoise) * windLeewardFactor,
                                                0.0, 1.0);
        snowCoverWeight = detail::applySurfaceMantleCapLayer(
            rawSnowMeters, snowCapFullOpticalThicknessMeters, 2.8, surficialDepositKindSnowMantle,
            surfaceVolumetricTerrain::volumetricMatterSnowFirn, snowCapLinearAlbedoRgb, snowCapSurfaceRoughness,
            sampleInOut, computeOptics);
    }
    if (!computeOptics) {
        return;
    }

    // Lekner & Dorf (1988) wet-surface darkening on unfrozen, snow-free surfaces.
    double effectiveWetness = 0.0;
    if (temperatureKelvin >= wetnessFreezingFloorTemperatureKelvin &&
        temperatureKelvin < liquidWaterSupercriticalCutoffKelvin) {
        effectiveWetness = std::clamp(preparedColumn.liveWetnessFraction * (1.0 - snowCoverWeight), 0.0, 1.0);
        if (effectiveWetness > 1.0e-4) {
            sampleInOut.linearAlbedoRgb =
                surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(sampleInOut.linearAlbedoRgb, effectiveWetness);
            sampleInOut.roughness =
                std::max(wetSurfaceMinimumRoughness,
                         sampleInOut.roughness - wetSurfaceRoughnessReduction * static_cast<float>(effectiveWetness));
        }
    }

    sampleInOut.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(sampleInOut.linearAlbedoRgb);
    sampleInOut.roughness = std::clamp(sampleInOut.roughness, 0.08f, 0.98f);
    sampleInOut.wetness = static_cast<float>(effectiveWetness);
}

} // namespace derivean::engine::terrainArchetypes
