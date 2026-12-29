#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastProfiles.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t clastSurvivalHashSalt = 0x434C415354535552ULL;

[[nodiscard]] inline double evaluateClastVisibilityWeight(const ArchetypeLodContext& lodContext) noexcept {
    return evaluateMicroClutterVisibilityWeight(lodContext);
}

// Pure physical detached-clast field evaluator (Selby 1993 angle-of-repose talus; Lekner & Dorf 1988 wet rock
// darkening; Kokaly et al. 2017 USGS mineral optics; docs/credits.md) emitting categories 1U..5U across all regimes.
[[nodiscard]] inline DetachedClastCandidateProfile evaluateDetachedClastProfile(
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    const ArchetypeVolumeSample& volumeSample, const core::Vector3Double& terrainNormalUnit,
    const core::Vector3Double& radialUpUnit, std::uint64_t variantHashBits) noexcept {
    using namespace surfaceVolumetricTerrain;

    if (regionalWeights.isFallback || volumeSample.isFallbackGrey) {
        return {};
    }
    const double moltenWeight = static_cast<double>(
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)]);
    const double waterWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)]);
    const double fallbackWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)]);
    if (moltenWeight > 0.05 || waterWeight > 0.05) {
        return evaluateMoltenOrOceanClastProfile(worldContext, volumeSample, moltenWeight, waterWeight,
                                                 variantHashBits);
    }

    const double landWeight = std::clamp(1.0 - moltenWeight - waterWeight - fallbackWeight, 0.0, 1.0);
    if (landWeight <= 0.05) {
        return {};
    }
    const double localTemperatureKelvin =
        sanitizeFiniteDouble(static_cast<double>(volumeSample.temperatureKelvin), defaultSurfaceTemperatureKelvin);
    const double wetnessFraction = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction));
    const double snowIceCover = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.snowIceCoverFraction));
    const double surfaceRoughness = std::clamp(static_cast<double>(volumeSample.roughness), 0.05, 1.0);
    const double upwardCosine = std::clamp(core::computeDotProduct(terrainNormalUnit, radialUpUnit), -1.0, 1.0);
    const double slopeGradient =
        computeTerrainSlopeGradient(terrainNormalUnit, radialUpUnit, worldContext.localSlopeGradient);

    const double talusMatter = evaluateMatterClassAffinity(volumeSample, volumetricMatterTalusScree);
    const double carbonateMatter = evaluateMatterClassAffinity(volumeSample, volumetricMatterCarbonateLimestone);
    const double bedrockMatter =
        std::max({evaluateMatterClassAffinity(volumeSample, volumetricMatterIgneousGranite),
                  evaluateMatterClassAffinity(volumeSample, volumetricMatterSandstoneSedimentary),
                  evaluateMatterClassAffinity(volumeSample, volumetricMatterMaficCrystalline), carbonateMatter,
                  evaluateMatterClassAffinity(volumeSample, volumetricMatterShaleFine)});
    const bool isCryospherePrimary = volumeSample.primaryMatterClass == volumetricMatterSnowFirn ||
                                     volumeSample.primaryMatterClass == volumetricMatterGlacialBlueIce;

    // 1. Water-worn rounded river boulders & cobbles (5U) along active wet fluvial channels and cascade pool aprons.
    double riverBoulderDensity = 0.0;
    if (localTemperatureKelvin >= 273.15 && localTemperatureKelvin < 373.0 && snowIceCover < 0.25 &&
        !isCryospherePrimary) {
        const double gentleBankGate = evaluateHermiteSmoothStep(0.68, 0.90, upwardCosine);
        const double wetChannelSignal = evaluateHermiteSmoothStep(0.24, 0.62, wetnessFraction) *
                                        (1.0 - evaluateHermiteSmoothStep(0.46, 0.64, surfaceRoughness));
        const double wetCobbleBarSignal = talusMatter * evaluateHermiteSmoothStep(0.25, 0.60, wetnessFraction);
        const double liveFlowSignal = evaluateHermiteSmoothStep(
            0.05, 0.35, sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond));
        const double nonTurfGuard =
            (volumeSample.primaryMatterClass == volumetricMatterOrganicTurfMoss && wetnessFraction < 0.70) ? 0.0 : 1.0;
        riverBoulderDensity = landWeight * gentleBankGate * nonTurfGuard *
                              std::max({wetChannelSignal, wetCobbleBarSignal, liveFlowSignal}) * 0.88;
    }

    // 2. Damp/dry karst carbonate rubble (3U) on exposed thick carbonate terrace shelves.
    double carbonateRubbleDensity = 0.0;
    if (!isCryospherePrimary && snowIceCover < 0.35 && carbonateMatter > 0.50 &&
        sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters) >= 12.0 && wetnessFraction >= 0.08 &&
        wetnessFraction < 0.55) {
        carbonateRubbleDensity = landWeight * carbonateMatter * evaluateHermiteSmoothStep(0.55, 0.82, upwardCosine) *
                                 (1.0 - evaluateHermiteSmoothStep(0.42, 0.55, wetnessFraction)) * 0.58;
    }

    // 3. Sharp angular talus/scree rock blocks (4U) on scree aprons, steep rock bases, moraines & crater slump chutes.
    double angularTalusDensity = 0.0;
    if (!isCryospherePrimary && snowIceCover < 0.55 && upwardCosine >= 0.36) {
        const double snowClearance = 1.0 - evaluateHermiteSmoothStep(0.20, 0.55, snowIceCover);
        const double reposeSeatability = evaluateHermiteSmoothStep(0.36, 0.62, upwardCosine);
        const double dryFactor = 1.0 - evaluateHermiteSmoothStep(0.40, 0.75, wetnessFraction);
        const double detailSlopeSignal =
            0.62 * evaluateHermiteSmoothStep(0.15, 1.20,
                                             static_cast<double>(volumeSample.threeDimensionalDetailAmplitudeMeters));
        const double steepRockSignal =
            bedrockMatter * std::max(evaluateHermiteSmoothStep(0.22, 0.65, slopeGradient), detailSlopeSignal) *
            dryFactor * 0.80;
        const double brittleFractureSignal =
            evaluateHermiteSmoothStep(0.26, 0.70, sanitizeClampedUnitDouble(worldContext.brittleDamage)) *
            (1.0 - evaluateHermiteSmoothStep(
                       0.08, 0.25, sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter))) *
            dryFactor * (0.45 + 0.38 * bedrockMatter);
        angularTalusDensity =
            landWeight * snowClearance * reposeSeatability *
            std::clamp(std::max({talusMatter * dryFactor * 0.94, steepRockSignal, brittleFractureSignal}), 0.0, 1.0);
    }

    if (riverBoulderDensity > 0.06 && riverBoulderDensity >= angularTalusDensity * 0.75) {
        const glm::vec3 wetLithologyRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
            evaluateDataDrivenLithologyAlbedoRgb(worldContext.basaltFraction, worldContext.felsicFraction,
                                                 worldContext.carbonateFraction,
                                                 worldContext.biogenicCarbonateFraction),
            std::max(wetnessFraction, 0.55));
        const float mirrorWaterBlend =
            static_cast<float>(evaluateHermiteSmoothStep(0.28, 0.08, surfaceRoughness) * 0.72 + 0.22);
        const glm::vec3 wetSampleRgb = surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(
            volumeSample.linearAlbedoRgb, std::clamp(wetnessFraction * 0.55, 0.15, 0.65));
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryRoundedRiverBoulder,
            .densityWeight = std::clamp(riverBoulderDensity, 0.0, 1.0),
            .minimumScaleMeters = roundedRiverBoulderMinimumScaleMeters,
            .maximumScaleMeters = roundedRiverBoulderMaximumScaleMeters,
            .scaleExponent = 1.55,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(glm::mix(wetSampleRgb, wetLithologyRgb, mirrorWaterBlend)),
            .roughness = static_cast<float>(std::lerp(0.46, 0.24, wetnessFraction)),
            .minimumRoughness = 0.22f,
            .maximumRoughness = 0.48f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.55,
            .seatingEmbedFraction = 0.18,
        };
    }
    if (carbonateRubbleDensity > 0.06 && carbonateRubbleDensity >= angularTalusDensity) {
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryCarbonateRubble,
            .densityWeight = std::clamp(carbonateRubbleDensity, 0.0, 1.0),
            .minimumScaleMeters = 0.18,
            .maximumScaleMeters = 0.88,
            .scaleExponent = 1.45,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb),
            .roughness = std::clamp(volumeSample.roughness, 0.52f, 0.90f),
            .minimumRoughness = 0.48f,
            .maximumRoughness = 0.92f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.62,
            .seatingEmbedFraction = 0.16,
        };
    }
    if (angularTalusDensity > 0.06) {
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryAngularTalusBlock,
            .densityWeight = std::clamp(angularTalusDensity, 0.0, 1.0),
            .minimumScaleMeters = angularTalusBlockMinimumScaleMeters,
            .maximumScaleMeters = angularTalusBlockMaximumScaleMeters,
            .scaleExponent = 1.75,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb),
            .roughness = std::clamp(volumeSample.roughness, 0.58f, 0.96f),
            .minimumRoughness = 0.55f,
            .maximumRoughness = 0.96f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.68,
            .seatingEmbedFraction = 0.22,
        };
    }
    return {};
}

[[nodiscard]] inline bool tryBuildDetachedClastInstance(
    const PlanetFixedLatticeCandidate& candidate, const core::Vector3Double& surfacePositionMeters,
    const core::Vector3Double& terrainNormalUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeVolumeSample& volumeSample, double visibilityWeight,
    ArchetypeInstanceRecord& instanceOut) noexcept {
    if (!(visibilityWeight > 0.0)) {
        return false;
    }
    const double survivalRoll =
        evaluateStratifiedCellSurvivalRoll(candidate.horizontalCell, candidate.verticalCell,
                                           mixSplitMix64Bits(candidate.cellSeed ^ clastSurvivalHashSalt));
    const DetachedClastCandidateProfile profile = evaluateDetachedClastProfile(
        worldContext, regionalWeights, volumeSample, terrainNormalUnit, candidate.unitDirection,
        mixSplitMix64Bits(candidate.cellSeed ^ 0x434C415354564152ULL));
    if (profile.categoryCode == 0U || !(profile.densityWeight > 0.0) ||
        !(survivalRoll <
          std::clamp((visibilityWeight * profile.densityWeight) / std::max(candidate.dominantAxisCosine, 0.577), 0.0,
                     1.0))) {
        return false;
    }

    const double scaleMeters =
        std::lerp(profile.minimumScaleMeters, profile.maximumScaleMeters,
                  std::pow(convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x3333333333333333ULL)),
                           profile.scaleExponent));
    const double yawRadians =
        2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x4444444444444444ULL));
    const float grainMultiplier = static_cast<float>(
        0.88 + 0.24 * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x5555555555555555ULL)));
    const float roughnessDelta = static_cast<float>(
        -0.05 + 0.10 * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x6666666666666666ULL)));
    const double slopeGradient =
        computeTerrainSlopeGradient(terrainNormalUnit, candidate.unitDirection, worldContext.localSlopeGradient);
    const double embedMeters =
        scaleMeters * (profile.seatingEmbedFraction + 0.16 * std::clamp(slopeGradient, 0.0, 1.0));

    instanceOut = ArchetypeInstanceRecord{
        .positionMeters =
            core::subtractVectors(surfacePositionMeters, core::scaleVector(candidate.unitDirection, embedMeters)),
        .normalUnit = sanitizeUnitDirectionVector(
            core::addVectors(core::scaleVector(candidate.unitDirection, 1.0 - profile.normalAlignmentFraction),
                             core::scaleVector(terrainNormalUnit, profile.normalAlignmentFraction))),
        .scaleMeters = static_cast<float>(scaleMeters),
        .yawRadians = static_cast<float>(yawRadians),
        .categoryCode = profile.categoryCode,
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(profile.linearAlbedoRgb * grainMultiplier),
        .roughness = std::clamp(profile.roughness + roughnessDelta, profile.minimumRoughness, profile.maximumRoughness),
        .temperatureKelvin = profile.temperatureKelvin,
        .deterministicSeed = candidate.cellSeed,
    };
    return true;
}

} // namespace derivean::engine::terrainArchetypes::detail
