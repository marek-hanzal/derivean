#pragma once

#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterClusterField.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceClutter::detail {

struct ClutterPlacementDecision {
    bool shouldSpawn = false;
    std::uint8_t archetypeIndex = 0U;
    double uniformScaleMeters = 0.5;
    double burialFraction = 0.28;
    double maximumTiltRadians = 0.12;
    double waterlineWeight = 0.0;
    double deflationLag = 0.0;
};

struct ClutterCandidateEnvironment {
    std::uint8_t tier = surfaceClutterNearDetailTier;
    double slopeGradient = 0.0;
    double heightAboveWaterMeters = 1.0e6;
    glm::dvec2 chartPointMeters{0.0, 0.0};
    std::uint64_t planetSeed = 0U;
    bool hasAtmosphere = true;
    bool hasResolvedProcess = false;
    surfaceExplorer::SurfaceMaterialLayerStack layerStack{};
    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    surfaceExplorer::SurfaceProcessPointSample processSample{};
    surfaceExplorer::MultiscaleLandformEvaluation landformEvaluation{};
};

[[nodiscard]] inline std::uint64_t seedSurfaceClutterCandidate(std::uint64_t planetSeed,
                                                               const SurfaceClutterTileKey& tileKey,
                                                               std::uint32_t candidateSlot) noexcept {
    std::uint64_t state = planetSeed ^ 0x6A09E667F3BCC909ULL;
    state ^= static_cast<std::uint64_t>(tileKey.tileIndexX) * 0x9E3779B97F4A7C15ULL;
    static_cast<void>(dualContouring::detail::advanceSplitMix64(state));
    state ^= static_cast<std::uint64_t>(tileKey.tileIndexZ) * 0xBF58476D1CE4E5B9ULL;
    static_cast<void>(dualContouring::detail::advanceSplitMix64(state));
    state ^= (static_cast<std::uint64_t>(tileKey.tier) << 32U) ^ static_cast<std::uint64_t>(candidateSlot);
    return dualContouring::detail::advanceSplitMix64(state);
}

[[nodiscard]] inline ClutterPlacementDecision evaluateClutterPlacementDecision(
    const ClutterCandidateEnvironment& environment, std::uint64_t& generatorState) noexcept {
    using namespace dualContouring::detail;
    using namespace surfaceExplorer;
    ClutterPlacementDecision decision{};

    if (!std::isfinite(environment.slopeGradient) || environment.slopeGradient > surfaceClutterMaximumSlopeGradient) {
        return decision;
    }

    const double talusCover = std::clamp(static_cast<double>(environment.layerStack.talusScreeCoverFraction), 0.0, 1.0);
    const double soilCover = std::clamp(static_cast<double>(environment.layerStack.soilCoverFraction), 0.0, 1.0);
    const double vegetationCover =
        std::clamp(static_cast<double>(environment.layerStack.vegetationCoverFraction), 0.0, 1.0);
    const double exposedBedrock =
        std::clamp(std::max(static_cast<double>(environment.opticalProperties.exposedBedrockStrata),
                            static_cast<double>(environment.landformEvaluation.exposedBedrockBoost)),
                   0.0, 1.0);
    const double glacierFraction =
        std::max(std::clamp(static_cast<double>(environment.processSample.equilibriumGlacierFraction), 0.0, 1.0),
                 std::clamp(static_cast<double>(environment.layerStack.glacialBlueIceFraction) *
                                static_cast<double>(environment.layerStack.snowBlanketFraction),
                            0.0, 1.0));
    const double duneSandWeight =
        std::clamp(static_cast<double>(environment.landformEvaluation.duneSandWeight), 0.0, 1.0);
    const double sandAccumulation =
        std::clamp(static_cast<double>(environment.processSample.sandAccumulationPotential), 0.0, 1.0);

    if (glacierFraction > 0.78 || duneSandWeight > 0.55 ||
        (sandAccumulation > 0.82 && talusCover < 0.12 && exposedBedrock < 0.20)) {
        return decision;
    }

    const double brittleDamage =
        std::clamp(std::max(static_cast<double>(environment.processSample.brittleDamage),
                            static_cast<double>(environment.processSample.maximumIncidentEdgeDamage)),
                   0.0, 1.0);
    const double glacialErosion =
        std::clamp(static_cast<double>(environment.processSample.glacialErosionDepthMeters) / 25.0, 0.0, 1.0);
    const double alluvialWeight =
        std::clamp(static_cast<double>(environment.landformEvaluation.alluvialFloorWeight), 0.0, 1.0);
    const double shoreWeight =
        std::clamp(std::max(static_cast<double>(environment.landformEvaluation.shorePlatformWeight),
                            static_cast<double>(environment.landformEvaluation.seaCliffExposureWeight)),
                   0.0, 1.0);
    const double deflationLag =
        std::clamp(static_cast<double>(environment.processSample.deflationLagPotential), 0.0, 1.0);
    decision.deflationLag = deflationLag;

    double waterlineWeight = 0.0;
    if (environment.heightAboveWaterMeters >= -surfaceClutterSubmergedWaterDepthCeilingMeters &&
        environment.heightAboveWaterMeters <= 3.2) {
        const double lowerFade = simulation::math::evaluateSmoothStep(-1.40, -0.55, environment.heightAboveWaterMeters);
        const double upperFade =
            1.0 - simulation::math::evaluateSmoothStep(1.80, 3.20, environment.heightAboveWaterMeters);
        waterlineWeight = lowerFade * upperFade;
    }
    decision.waterlineWeight = waterlineWeight;

    const double slopeFactor = simulation::math::evaluateSmoothStep(0.14, 0.68, environment.slopeGradient);
    const double talusSignal = std::max({
        talusCover,
        0.88 * static_cast<double>(environment.landformEvaluation.talusApronWeight),
        0.82 * static_cast<double>(environment.landformEvaluation.fractureBrecciaWeight),
        0.78 * static_cast<double>(environment.landformEvaluation.glacialMoraineWeight),
        0.74 * exposedBedrock * (0.45 + 0.55 * std::max({brittleDamage, glacialErosion, slopeFactor})),
        0.65 * brittleDamage * (0.35 + 0.65 * slopeFactor),
    });
    const double waterCobbleSignal = std::max({
        waterlineWeight * (1.0 - 0.65 * static_cast<double>(environment.landformEvaluation.beachSandWeight)),
        0.90 * alluvialWeight,
        0.76 * static_cast<double>(environment.landformEvaluation.riparianWetnessBoost),
        0.85 * shoreWeight,
    });
    const double bareGroundGate = (1.0 - simulation::math::evaluateSmoothStep(0.10, 0.28, vegetationCover)) *
                                  (1.0 - simulation::math::evaluateSmoothStep(0.18, 0.38, soilCover));
    const double ariditySignal =
        !environment.hasAtmosphere
            ? 0.72
            : std::max(deflationLag,
                       0.65 * simulation::math::evaluateSmoothStep(
                                  1.2, 3.2, static_cast<double>(environment.processSample.budykoAridityIndex)));
    const double aridLagSignal =
        bareGroundGate * std::max({ariditySignal, 0.72 * exposedBedrock, 0.55 * brittleDamage});

    const double meadowSuppressionWeight =
        simulation::math::evaluateSmoothStep(0.30, 0.52, vegetationCover) *
        (1.0 - simulation::math::evaluateSmoothStep(0.20, 0.36, environment.slopeGradient)) *
        (1.0 - simulation::math::evaluateSmoothStep(0.20, 0.42, exposedBedrock)) *
        (1.0 - simulation::math::evaluateSmoothStep(0.12, 0.32, talusCover));
    const double flatPlainWeight = (1.0 - meadowSuppressionWeight) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.04, 0.10, environment.slopeGradient)) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.10, 0.26, talusCover)) *
                                   (1.0 - simulation::math::evaluateSmoothStep(0.24, 0.48, exposedBedrock));
    const double snowCover = std::clamp(std::max(static_cast<double>(environment.layerStack.snowBlanketFraction),
                                                 static_cast<double>(environment.opticalProperties.snowIceCover)),
                                        0.0, 1.0);
    const bool isMacroTier = environment.tier == surfaceClutterMacroBoulderTier;
    const double snowAttenuation =
        1.0 - (isMacroTier ? 0.35 : 0.68) * simulation::math::evaluateSmoothStep(0.62, 0.98, snowCover);

    const double dominantActivity = std::max({talusSignal, waterCobbleSignal, aridLagSignal});
    const double activityRamp = simulation::math::evaluateSmoothStep(0.08, 0.72, dominantActivity);
    const double baseProbability = isMacroTier
                                       ? std::clamp(0.72 * activityRamp * (0.65 + 0.35 * slopeFactor), 0.0, 0.80)
                                       : std::clamp(0.04 + 0.80 * activityRamp, 0.0, 0.86);
    const double clusterField =
        evaluateSurfaceClutterClusterField(environment.chartPointMeters, environment.planetSeed);
    const double spawnProbability = evaluateClusteredClutterSpawnProbability(
        baseProbability, clusterField, vegetationCover, environment.slopeGradient, exposedBedrock, talusCover,
        talusSignal, slopeFactor, snowAttenuation, meadowSuppressionWeight, flatPlainWeight, isMacroTier);

    if (sampleUnitInterval(generatorState) >= spawnProbability) {
        return decision;
    }

    const double familyRoll = sampleUnitInterval(generatorState);
    const auto variantOffset =
        static_cast<std::uint32_t>(advanceSplitMix64(generatorState) % surfaceClutterVariantsPerFamily);
    const double scaleRoll = sampleUnitInterval(generatorState);
    const bool beddedSedimentary =
        environment.layerStack.lithologyFamily == surfaceLithologyFamilySandstoneSedimentary ||
        environment.layerStack.lithologyFamily == surfaceLithologyFamilyLimestoneCarbonate ||
        environment.layerStack.lithologyFamily == surfaceLithologyFamilyShaleFine;

    double cobbleShare = 0.0;
    double pebbleShare = 0.0;
    double slabShare = 0.0;
    double nonMeadowScaleMeters = 0.30;
    if (waterCobbleSignal >= talusSignal && waterCobbleSignal >= aridLagSignal) {
        if (isMacroTier) {
            slabShare = 0.38 * simulation::math::evaluateSmoothStep(0.25, 0.45, shoreWeight);
            cobbleShare = 1.0 - slabShare;
            const double maximumScaleMeters = 1.85 - 0.60 * flatPlainWeight;
            nonMeadowScaleMeters = 0.68 + (maximumScaleMeters - 0.68) * scaleRoll;
        } else {
            cobbleShare = 0.56;
            pebbleShare = 0.44;
            nonMeadowScaleMeters = 0.16 + (0.44 - 0.16) * scaleRoll;
        }
    } else if (aridLagSignal > talusSignal) {
        if (isMacroTier) {
            slabShare = 0.58;
            const double maximumScaleMeters = 2.05 - 0.70 * flatPlainWeight;
            nonMeadowScaleMeters = 0.68 + (maximumScaleMeters - 0.68) * scaleRoll;
        } else {
            slabShare = 0.50;
            pebbleShare = 0.50;
            nonMeadowScaleMeters = 0.17 + (0.45 - 0.17) * scaleRoll;
        }
    } else {
        if (isMacroTier) {
            slabShare = beddedSedimentary ? 0.48 : 0.30;
            const double sizeDistribution = std::pow(scaleRoll, 1.35 - 0.55 * slopeFactor);
            const double rawTalusScaleMeters = 0.72 + (0.65 + 0.35 * slopeFactor) * sizeDistribution * 1.65;
            nonMeadowScaleMeters = 0.72 + (rawTalusScaleMeters - 0.72) * (1.0 - 0.35 * flatPlainWeight);
        } else {
            pebbleShare = 0.46;
            slabShare = 0.20;
            nonMeadowScaleMeters = 0.18 + (0.46 - 0.18) * scaleRoll;
        }
    }

    const double blendedCobbleShare = cobbleShare + meadowSuppressionWeight * (0.65 - cobbleShare);
    const double blendedPebbleShare = pebbleShare + meadowSuppressionWeight * (0.35 - pebbleShare);
    const double blendedSlabShare = slabShare * (1.0 - meadowSuppressionWeight);
    std::uint32_t familyBase = surfaceClutterTalusBlockBaseArchetype;
    if (familyRoll < blendedCobbleShare) {
        familyBase = surfaceClutterWaterCobbleBaseArchetype;
    } else if (familyRoll < blendedCobbleShare + blendedPebbleShare) {
        familyBase = surfaceClutterPebbleClusterBaseArchetype;
    } else if (familyRoll < blendedCobbleShare + blendedPebbleShare + blendedSlabShare) {
        familyBase = surfaceClutterCliffSlabBaseArchetype;
    }
    const double meadowScaleMeters =
        isMacroTier ? (0.66 + (1.15 - 0.66) * scaleRoll) : (0.16 + (0.38 - 0.16) * scaleRoll);
    decision.uniformScaleMeters =
        nonMeadowScaleMeters + meadowSuppressionWeight * (meadowScaleMeters - nonMeadowScaleMeters);

    decision.shouldSpawn = true;
    decision.archetypeIndex = static_cast<std::uint8_t>(familyBase + variantOffset);
    decision.burialFraction =
        sampleUniformRange(generatorState, surfaceClutterMinimumBurialFraction, surfaceClutterMaximumBurialFraction);
    decision.maximumTiltRadians =
        (familyBase == surfaceClutterCliffSlabBaseArchetype || familyBase == surfaceClutterPebbleClusterBaseArchetype)
            ? 0.08
            : 0.15;
    return decision;
}

} // namespace derivean::engine::surfaceClutter::detail
