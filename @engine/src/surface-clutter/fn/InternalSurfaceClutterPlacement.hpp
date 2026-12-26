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

    const bool isLushVegetatedMeadow =
        vegetationCover > 0.35 && environment.slopeGradient < 0.28 && exposedBedrock < 0.28 && talusCover < 0.18;
    const bool isDeadFlatPlain =
        !isLushVegetatedMeadow && environment.slopeGradient < 0.06 && talusCover < 0.15 && exposedBedrock < 0.35;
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
        talusSignal, slopeFactor, snowAttenuation, isLushVegetatedMeadow, isDeadFlatPlain, isMacroTier);

    if (sampleUnitInterval(generatorState) >= spawnProbability) {
        return decision;
    }

    const double familyRoll = sampleUnitInterval(generatorState);
    const auto variantOffset =
        static_cast<std::uint32_t>(advanceSplitMix64(generatorState) % surfaceClutterVariantsPerFamily);
    const bool beddedSedimentary =
        environment.layerStack.lithologyFamily == surfaceLithologyFamilySandstoneSedimentary ||
        environment.layerStack.lithologyFamily == surfaceLithologyFamilyLimestoneCarbonate ||
        environment.layerStack.lithologyFamily == surfaceLithologyFamilyShaleFine;

    std::uint32_t familyBase = surfaceClutterTalusBlockBaseArchetype;
    if (isLushVegetatedMeadow) {
        familyBase =
            familyRoll < 0.65 ? surfaceClutterWaterCobbleBaseArchetype : surfaceClutterPebbleClusterBaseArchetype;
        decision.uniformScaleMeters = isMacroTier ? sampleUniformRange(generatorState, 0.66, 1.15)
                                                  : sampleUniformRange(generatorState, 0.16, 0.38);
    } else if (waterCobbleSignal >= talusSignal && waterCobbleSignal >= aridLagSignal) {
        if (isMacroTier) {
            familyBase = (familyRoll < 0.62 || shoreWeight < 0.35) ? surfaceClutterWaterCobbleBaseArchetype
                                                                   : surfaceClutterCliffSlabBaseArchetype;
            decision.uniformScaleMeters = sampleUniformRange(generatorState, 0.68, isDeadFlatPlain ? 1.25 : 1.85);
        } else {
            familyBase =
                familyRoll < 0.56 ? surfaceClutterWaterCobbleBaseArchetype : surfaceClutterPebbleClusterBaseArchetype;
            decision.uniformScaleMeters = sampleUniformRange(generatorState, 0.16, 0.44);
        }
    } else if (aridLagSignal > talusSignal) {
        if (isMacroTier) {
            familyBase =
                familyRoll < 0.58 ? surfaceClutterCliffSlabBaseArchetype : surfaceClutterTalusBlockBaseArchetype;
            decision.uniformScaleMeters = sampleUniformRange(generatorState, 0.68, isDeadFlatPlain ? 1.35 : 2.05);
        } else {
            familyBase =
                familyRoll < 0.50 ? surfaceClutterCliffSlabBaseArchetype : surfaceClutterPebbleClusterBaseArchetype;
            decision.uniformScaleMeters = sampleUniformRange(generatorState, 0.17, 0.45);
        }
    } else {
        if (isMacroTier) {
            const double slabShare = beddedSedimentary ? 0.48 : 0.30;
            familyBase =
                familyRoll < slabShare ? surfaceClutterCliffSlabBaseArchetype : surfaceClutterTalusBlockBaseArchetype;
            const double sizeDistribution = std::pow(sampleUnitInterval(generatorState), 1.35 - 0.55 * slopeFactor);
            decision.uniformScaleMeters = 0.72 + (0.65 + 0.35 * slopeFactor) * sizeDistribution * 1.65;
        } else {
            familyBase = familyRoll < 0.46 ? surfaceClutterPebbleClusterBaseArchetype
                                           : (familyRoll < 0.80 ? surfaceClutterTalusBlockBaseArchetype
                                                                : surfaceClutterCliffSlabBaseArchetype);
            decision.uniformScaleMeters = sampleUniformRange(generatorState, 0.18, 0.46);
        }
    }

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
