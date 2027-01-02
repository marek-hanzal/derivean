// Cohesive fold-belt relief evaluator (279 lines): combines domain-warped thrust spines, multifractal ridges, glacial
// cirque excavation, fall-line gullies, scree aprons, and Regional -> Meso -> Site valley/ridge modulation.
#pragma once

#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalFlagshipHeroLandmarks.hpp"
#include "terrain-archetypes/fn/InternalOrogenicErosionGullies.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalOrogenicRidgePrimitives.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicReliefPointSample {
    double reliefMeters = 0.0;
    double talusApronWeight = 0.0;
    double cirqueBowlWeight = 0.0;
    double primaryRidgeFraction = 0.0;
    double foliationPhase = 0.5;
    double couloirConcavity = 0.0;
    double buttressExposure = 0.0;
    double structuralBenchMask = 0.0;
    double valleyFloorWeight = 0.0;
    double channelBenchWeight = 0.0;
};

struct OrogenicMacroEvaluationSample {
    double reliefMeters = 0.0;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
    double talusApronWeight = 0.0;
    double cirqueBowlWeight = 0.0;
    double primaryRidgeFraction = 0.0;
    double foliationPhase = 0.5;
    double couloirConcavity = 0.0;
    double buttressExposure = 0.0;
    double structuralBenchMask = 0.0;
    double valleyFloorWeight = 0.0;
    double channelBenchWeight = 0.0;
};

// Continuous interconnected fold-belt geomorphology modulated by the Regional -> Meso -> Site multiscale skeleton:
// domain-warped asymmetric thrust spines & pyramidal horns concentrated along mesoscale ridge spines, sweeping scree
// aprons along midslopes/footslopes, and broad 1-5 km alluvial valley corridors breaking up monotonous massifs.
[[nodiscard]] inline OrogenicReliefPointSample evaluateOrogenicReliefPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const std::array<double, 6U>& axisWeights,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext = nullptr) noexcept {
    constexpr double primaryWavelengthMeters = 3'600.0;
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const double vigor = computeOrogenicReliefVigor(worldContext);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);

    multiscaleField::MultiscaleFieldContext localMultiscaleContext{};
    if (multiscaleContext == nullptr) {
        multiscaleField::PlanetaryTruthSample truthSample =
            multiscaleField::buildPlanetaryTruthSampleFromWorldContext(worldContext);
        truthSample.surfaceUnitNormal = unitDirection;
        localMultiscaleContext =
            multiscaleField::evaluateMultiscaleFieldContext(truthSample, sphereSurfaceMeters, seed);
    }
    const multiscaleField::MultiscaleFieldContext& activeMultiscale =
        multiscaleContext != nullptr ? *multiscaleContext : localMultiscaleContext;
    const double mesoRidgeSpine = sanitizeClampedUnitDouble(activeMultiscale.meso.ridgeSpineFactor);
    const double mesoMidslope = sanitizeClampedUnitDouble(activeMultiscale.meso.midslopeGradientFactor);
    const double mesoValleyFloor = sanitizeClampedUnitDouble(activeMultiscale.meso.valleyFloorWeight);
    const double siteOutcrop = sanitizeClampedUnitDouble(activeMultiscale.site.outcropExposureWeight);
    const double siteFootslope = sanitizeClampedUnitDouble(activeMultiscale.site.footslopeApronWeight);
    const double siteChannelBench = sanitizeClampedUnitDouble(activeMultiscale.site.channelBenchWeight);
    const double signedMesoReliefMeters = sanitizeFiniteDouble(activeMultiscale.meso.signedMesoReliefMeters, 0.0);

    // 3D planet-fixed multi-scale organic domain warp (breaks all regularity & grid alignment).
    const OrogenicDomainWarpSample warp = evaluateOrogenicDomainWarp(sphereSurfaceMeters, seed);
    const core::Vector3Double& warpedSurfaceMeters = warp.warpedSurfaceMeters;

    // Preserve macro mountain silhouettes 100% invariant across visible clipmap Rings 0..6 (0..24 km) using physical
    // Shannon-Nyquist bounds so alpine ridges, cirques, and thrust horns never grow as the camera approaches.
    const double nyquistPrimary =
        evaluateMacroSilhouetteNyquistWeight(primaryWavelengthMeters, horizontalFilterWidthMeters);
    const double nyquistRidgeOne = evaluateMacroSilhouetteNyquistWeight(1'950.0, horizontalFilterWidthMeters);
    const double nyquistRidgeTwo = evaluateMacroSilhouetteNyquistWeight(920.0, horizontalFilterWidthMeters);
    const double nyquistRidgeThree = evaluateMacroSilhouetteNyquistWeight(420.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFour = evaluateWavelengthNyquistWeight(195.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFive = evaluateWavelengthNyquistWeight(115.0, horizontalFilterWidthMeters);
    const double nyquistRidgeSix = evaluateWavelengthNyquistWeight(48.0, horizontalFilterWidthMeters);
    const double nyquistCirque = evaluateMacroSilhouetteNyquistWeight(1'050.0, horizontalFilterWidthMeters);

    // 1. Asymmetric domain-warped continental thrust-sheet fold belt aligned smoothly with tectonicStrikeWorldUnit.
    const OrogenicFoldSpineGradientSample foldSpineSample = evaluateOrogenicFoldSpineWithGradient(
        unitDirection, planetRadiusMeters, vigor, warp.warpPrimaryX, warp.warpDetailY, frames, axisWeights);
    const double foldSpineFraction = foldSpineSample.foldSpineFraction;
    const double regionalEnvelopeMeters = foldSpineSample.regionalEnvelopeMeters;
    const core::Vector3Double& foldSpineGradient = foldSpineSample.tangentGradientPerMeter;

    // 2. Steep razor-edged rotated 3D ridged multifractal spines, branching spurs, and deep V-shaped glacial valleys.
    const OrogenicRidgedGradientSample ridgeOneSample =
        nyquistRidgeOne > 1.0e-4 ? evaluateSharpRidgedOctaveWithGradient(warpedSurfaceMeters, frames[0U], 1'950.0, 1.78,
                                                                         seed ^ 0x524944474531ULL)
                                 : OrogenicRidgedGradientSample{.value = 0.42};
    const OrogenicRidgedGradientSample ridgeTwoSample =
        nyquistRidgeTwo > 1.0e-4 ? evaluateSharpRidgedOctaveWithGradient(warpedSurfaceMeters, frames[2U], 920.0, 1.88,
                                                                         seed ^ 0x524944474532ULL)
                                 : OrogenicRidgedGradientSample{.value = 0.42};
    const double ridgeOne = ridgeOneSample.value;
    const double ridgeTwo = ridgeTwoSample.value;
    const double ridgeThree =
        nyquistRidgeThree > 1.0e-4
            ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[4U], 420.0, 1.95, seed ^ 0x524944474533ULL)
            : 0.42;
    const double ridgeFour =
        nyquistRidgeFour > 1.0e-4
            ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[1U], 195.0, 2.02, seed ^ 0x524944474534ULL)
            : 0.42;
    const double ridgeFive =
        nyquistRidgeFive > 1.0e-4
            ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[3U], 115.0, 2.05, seed ^ 0x524944474535ULL)
            : 0.42;
    const double ridgeSix = nyquistRidgeSix > 1.0e-4 ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[5U], 48.0,
                                                                                 1.95, seed ^ 0x524944474536ULL)
                                                     : 0.42;

    const double massifSkeleton = std::clamp(0.45 * foldSpineFraction + 0.55 * ridgeOne, 0.0, 1.0);
    const double hierarchyOne = std::clamp(0.24 + 0.76 * massifSkeleton, 0.0, 1.0);
    const double hierarchyTwo = std::clamp(0.16 + 0.84 * massifSkeleton * (0.40 + 0.60 * ridgeTwo), 0.0, 1.0);
    const double hierarchyThree = std::clamp(0.12 + 0.88 * massifSkeleton * (0.35 + 0.65 * ridgeThree), 0.0, 1.0);

    // 3. Domain-warped Voronoi glacial cirque amphitheaters carving steep rock headwalls & pyramidal horns.
    const core::Vector3Double cirquePositionMeters{
        sphereSurfaceMeters.coordinateX + 185.0 * warp.warpDetailZ,
        sphereSurfaceMeters.coordinateY + 185.0 * warp.warpDetailX,
        sphereSurfaceMeters.coordinateZ + 185.0 * warp.warpDetailY,
    };
    const double cirqueBowlRaw =
        nyquistCirque > 1.0e-4 ? evaluateGlacialCirqueBowlFactor(cirquePositionMeters, 1'050.0, seed) : 0.14;
    const double resolvedCirqueBowl = 0.14 + (cirqueBowlRaw - 0.14) * nyquistCirque;
    const double cirqueFlankMask = evaluateHermiteSmoothStep(0.26, 0.60, massifSkeleton) *
                                   (1.0 - 0.30 * evaluateHermiteSmoothStep(0.88, 0.995, massifSkeleton));
    const double cirqueExcavationMeters = -285.0 * vigor * resolvedCirqueBowl * cirqueFlankMask;

    // Dramatic alpine relief organized by the mesoscale skeleton: towering peaks along ridge spines, scree-draped
    // midslopes, and broad 1-5 km alluvial valley corridors where jagged spikes attenuate smoothly into valley floors.
    const double valleyFloorOpening =
        evaluateHermiteSmoothStep(0.32, 0.84, mesoValleyFloor) * (1.0 - 0.65 * mesoRidgeSpine);
    const double massifRidgeGain =
        (0.86 + 0.28 * mesoRidgeSpine + 0.12 * siteOutcrop) * (1.0 - 0.66 * valleyFloorOpening);
    const double mesoEnvelopeOffsetMeters = 0.26 * signedMesoReliefMeters;
    // Preserve full positive macro mountain silhouette height across coarse horizon clipmap rings (Rings 7..8,
    // 25..786 km) by relaxing unresolved fold/ridge octaves toward their mesoscale ridge-spine macro mean instead of
    // zero, eliminating -500..-1,400 m horizon pancake collapse while keeping fine-ring relief bit-identical.
    const double resolvedFoldSpine =
        (0.42 + 0.30 * mesoRidgeSpine) + (foldSpineFraction - (0.42 + 0.30 * mesoRidgeSpine)) * nyquistPrimary;
    const double resolvedRidgeOne =
        (0.42 + 0.25 * mesoRidgeSpine) + (ridgeOne - (0.42 + 0.25 * mesoRidgeSpine)) * nyquistRidgeOne;
    const double resolvedRidgeTwo = 0.42 + (ridgeTwo - 0.42) * nyquistRidgeTwo;
    const double resolvedRidgeThree = 0.42 + (ridgeThree - 0.42) * nyquistRidgeThree;

    const double heroSpireReliefMeters =
        (1.0 - 0.85 * valleyFloorOpening) * evaluateOrogenicHeroThrustSpireMeters(warpedSurfaceMeters, massifSkeleton,
                                                                                  vigor, horizontalFilterWidthMeters,
                                                                                  frames, seed);
    // All primary mountain peak prominence lives in macro octaves resolved through Ring 6 (920 m .. 3,600 m, up to
    // 24.6 km) while sub-500 m octaves stay strictly zero-mean and restrained so peaks never explode upward at 6.1 km!
    const double rawBedrockReliefMeters =
        regionalEnvelopeMeters + mesoEnvelopeOffsetMeters +
        vigor * (-600.0 + massifRidgeGain * (1000.0 * resolvedFoldSpine + 880.0 * resolvedRidgeOne +
                                             610.0 * hierarchyOne * (resolvedRidgeTwo - 0.22) +
                                             75.0 * hierarchyTwo * (resolvedRidgeThree - 0.42) +
                                             16.0 * nyquistRidgeFour * hierarchyThree * (ridgeFour - 0.42) +
                                             6.0 * nyquistRidgeFive * hierarchyThree * (ridgeFive - 0.42) +
                                             2.5 * nyquistRidgeSix * hierarchyThree * (ridgeSix - 0.42))) +
        cirqueExcavationMeters * (1.0 - 0.65 * valleyFloorOpening) + heroSpireReliefMeters;

    // 4. Broad winding valley trough rounding, fall-line dendritic gullies/buttresses & footslope scree fans.
    const double narrowValleyTroughMeters =
        regionalEnvelopeMeters + 0.20 * mesoEnvelopeOffsetMeters - (500.0 + 45.0 * valleyFloorOpening) * vigor;
    const double valleySmoothRadiusMeters = 68.0 + 54.0 * valleyFloorOpening;
    const double valleyRoundedReliefMeters =
        evaluatePolynomialSmoothMaximum(rawBedrockReliefMeters, narrowValleyTroughMeters, valleySmoothRadiusMeters);
    const double heightAboveTroughMeters = std::max(0.0, valleyRoundedReliefMeters - narrowValleyTroughMeters);

    // Keep fall-line direction anchored smoothly to the macro cordillera (foldSpine + ridgeOne + gentle ridgeTwo) so
    // sharp secondary arete crests never spin the contour tangent rapidly or form sawtooth fringes.
    const core::Vector3Double rawMacroGradient = core::scaleVector(
        core::addVectors(core::addVectors(core::scaleVector(foldSpineGradient, 960.0 * nyquistPrimary),
                                          core::scaleVector(ridgeOneSample.gradientPerMeter, 840.0 * nyquistRidgeOne)),
                         core::scaleVector(ridgeTwoSample.gradientPerMeter, 165.0 * nyquistRidgeTwo * hierarchyOne)),
        vigor);
    const core::Vector3Double macroTangentGradient = core::subtractVectors(
        rawMacroGradient, core::scaleVector(unitDirection, core::computeDotProduct(rawMacroGradient, unitDirection)));
    const OrogenicErosionGullySample gullySample = evaluateOrogenicErosionGullies(
        unitDirection, sphereSurfaceMeters, warpedSurfaceMeters, macroTangentGradient, massifSkeleton,
        heightAboveTroughMeters, vigor, horizontalFilterWidthMeters, frames, seed);

    const double screeFanNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 290.0, seed ^ 0x534352454531ULL);
    const double lowerCliffBaseWindow = evaluateHermiteSmoothStep(24.0, 160.0, heightAboveTroughMeters) *
                                        (1.0 - evaluateHermiteSmoothStep(290.0, 640.0, heightAboveTroughMeters));
    const double resolvedScreeProfile = 0.725 + ((0.45 + 0.55 * screeFanNoise) - 0.725) * nyquistRidgeThree;
    const double screeApronDepositMeters =
        38.0 * vigor * lowerCliffBaseWindow * resolvedScreeProfile * (1.0 + 0.35 * siteFootslope);
    const double finalReliefMeters = valleyRoundedReliefMeters +
                                     gullySample.reliefDeltaMeters * (1.0 - 0.70 * valleyFloorOpening) +
                                     screeApronDepositMeters;
    const double talusWeight =
        std::clamp(std::max({lowerCliffBaseWindow * (0.50 + 0.50 * screeFanNoise) * (1.0 - 0.60 * cirqueBowlRaw),
                             0.92 * gullySample.screeChuteFactor,
                             0.75 * siteFootslope * (0.45 + 0.55 * mesoMidslope) * (1.0 - 0.60 * mesoRidgeSpine)}),
                   0.0, 1.0);

    // 5. Heavily warped irregular metamorphic foliation (zero horizontal contour barcode scanlines).
    const double foliationBandNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 155.0, seed ^ 0x464F4C4931ULL);
    const double foliationFineNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 52.0, seed ^ 0x464F4C4932ULL);
    const double foliationWave = std::clamp(
        0.48 * foliationBandNoise + 0.27 * foliationFineNoise + 0.25 * gullySample.structuralBenchMask, 0.0, 1.0);

    return OrogenicReliefPointSample{
        .reliefMeters = finalReliefMeters,
        .talusApronWeight = talusWeight,
        .cirqueBowlWeight = std::clamp(cirqueBowlRaw * cirqueFlankMask, 0.0, 1.0),
        .primaryRidgeFraction = massifSkeleton,
        .foliationPhase = foliationWave,
        .couloirConcavity = gullySample.couloirConcavity,
        .buttressExposure = gullySample.buttressExposure,
        .structuralBenchMask = gullySample.structuralBenchMask,
        .valleyFloorWeight = mesoValleyFloor,
        .channelBenchWeight = siteChannelBench,
    };
}

[[nodiscard]] inline OrogenicMacroEvaluationSample evaluateOrogenicFoldBeltMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext = nullptr) noexcept {
    const core::Vector3Double unitDirection = resolveQuerySurfaceUnitDirection(queryPositionMeters, worldContext);
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const auto& frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
    const auto axisWeights = computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
    const OrogenicReliefPointSample center = evaluateOrogenicReliefPoint(
        unitDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights, multiscaleContext);
    const double probeStepMeters = std::clamp(0.5 * horizontalFilterWidthMeters, 2.0, 28.0);
    const MacroLandformSlopeSample slopeSample = evaluatePlanetaryMacroSlopeFromRelief(
        unitDirection, planetRadiusMeters, center.reliefMeters, probeStepMeters,
        [&](const core::Vector3Double& probeDirection) noexcept {
            return evaluateOrogenicReliefPoint(probeDirection, worldContext, horizontalFilterWidthMeters, frames,
                                               axisWeights)
                .reliefMeters;
        });
    return OrogenicMacroEvaluationSample{
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeSample.macroSlopeGradient,
        .macroUpwardNormalCosine = slopeSample.macroUpwardNormalCosine,
        .talusApronWeight = center.talusApronWeight,
        .cirqueBowlWeight = center.cirqueBowlWeight,
        .primaryRidgeFraction = center.primaryRidgeFraction,
        .foliationPhase = center.foliationPhase,
        .couloirConcavity = center.couloirConcavity,
        .buttressExposure = center.buttressExposure,
        .structuralBenchMask = center.structuralBenchMask,
        .valleyFloorWeight = center.valleyFloorWeight,
        .channelBenchWeight = center.channelBenchWeight,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
