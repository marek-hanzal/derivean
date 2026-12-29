#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalFlagshipHeroLandmarks.hpp"
#include "terrain-archetypes/fn/InternalOrogenicErosionGullies.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalOrogenicRidgePrimitives.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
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
};

// Continuous interconnected Swiss Alps / Dolomites fold-belt geomorphology: domain-warped asymmetric thrust spines,
// multi-scale rotated ridged multifractal branching aretes & deep V-valleys (Musgrave et al. 1989; zero washboard
// ripples, zero flat tablelands), Voronoi glacial cirque amphitheaters carving sheer pyramidal horns, and coalescing
// ~33-deg cliff-base talus scree cones.
[[nodiscard]] inline OrogenicReliefPointSample evaluateOrogenicReliefPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const std::array<double, 6U>& axisWeights) noexcept {
    constexpr double primaryWavelengthMeters = 3'600.0;
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double vigor = computeOrogenicReliefVigor(worldContext);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);

    // 3D planet-fixed multi-scale organic domain warp (breaks all regularity & grid alignment).
    const OrogenicDomainWarpSample warp = evaluateOrogenicDomainWarp(sphereSurfaceMeters, seed);
    const core::Vector3Double& warpedSurfaceMeters = warp.warpedSurfaceMeters;

    const double nyquistPrimary = evaluateWavelengthNyquistWeight(primaryWavelengthMeters, horizontalFilterWidthMeters);
    const double nyquistRidgeOne = evaluateWavelengthNyquistWeight(1'950.0, horizontalFilterWidthMeters);
    const double nyquistRidgeTwo = evaluateWavelengthNyquistWeight(920.0, horizontalFilterWidthMeters);
    const double nyquistRidgeThree = evaluateWavelengthNyquistWeight(420.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFour = evaluateWavelengthNyquistWeight(195.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFive = evaluateWavelengthNyquistWeight(115.0, horizontalFilterWidthMeters);
    const double nyquistRidgeSix = evaluateWavelengthNyquistWeight(48.0, horizontalFilterWidthMeters);
    const double nyquistCirque = evaluateWavelengthNyquistWeight(1'050.0, horizontalFilterWidthMeters);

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
        nyquistCirque > 1.0e-4 ? evaluateGlacialCirqueBowlFactor(cirquePositionMeters, 1'050.0, seed) : 0.0;
    const double cirqueFlankMask = evaluateHermiteSmoothStep(0.26, 0.60, massifSkeleton) *
                                   (1.0 - 0.30 * evaluateHermiteSmoothStep(0.88, 0.995, massifSkeleton));
    const double cirqueExcavationMeters = -285.0 * vigor * cirqueBowlRaw * cirqueFlankMask * nyquistCirque;

    // Dramatic alpine relief (-620 m deep incised valleys to +1,520 m towering Matterhorn horns -> 45-68 deg rock
    // walls).
    const double heroSpireReliefMeters = evaluateOrogenicHeroThrustSpireMeters(
        warpedSurfaceMeters, massifSkeleton, vigor, horizontalFilterWidthMeters, frames, seed);
    const double rawBedrockReliefMeters =
        regionalEnvelopeMeters +
        vigor * (-640.0 + 960.0 * nyquistPrimary * foldSpineFraction + 840.0 * nyquistRidgeOne * ridgeOne +
                 470.0 * nyquistRidgeTwo * hierarchyOne * (ridgeTwo - 0.22) +
                 230.0 * nyquistRidgeThree * hierarchyTwo * (ridgeThree - 0.26) +
                 94.0 * nyquistRidgeFour * hierarchyThree * (ridgeFour - 0.30) +
                 42.0 * nyquistRidgeFive * hierarchyThree * (ridgeFive - 0.34) +
                 15.0 * nyquistRidgeSix * hierarchyThree * (ridgeSix - 0.36)) +
        cirqueExcavationMeters + heroSpireReliefMeters;

    // 4. Narrow winding glacial valley trough rounding, fall-line dendritic gullies/buttresses & scree fans.
    const double narrowValleyTroughMeters = regionalEnvelopeMeters - 520.0 * vigor;
    const double valleyRoundedReliefMeters =
        evaluatePolynomialSmoothMaximum(rawBedrockReliefMeters, narrowValleyTroughMeters, 68.0);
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
    const double screeApronDepositMeters =
        38.0 * vigor * lowerCliffBaseWindow * (0.45 + 0.55 * screeFanNoise) * nyquistRidgeFour;
    const double finalReliefMeters =
        valleyRoundedReliefMeters + gullySample.reliefDeltaMeters + screeApronDepositMeters;
    const double talusWeight =
        std::clamp(std::max(lowerCliffBaseWindow * (0.50 + 0.50 * screeFanNoise) * (1.0 - 0.60 * cirqueBowlRaw),
                            0.92 * gullySample.screeChuteFactor),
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
    };
}

[[nodiscard]] inline OrogenicMacroEvaluationSample evaluateOrogenicFoldBeltMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryPositionMeters) && core::computeVectorLength(queryPositionMeters) > 1.0
            ? queryPositionMeters
            : worldContext.unitDirection);
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const auto& frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
    const auto axisWeights = computeOrogenicAxisWeights(unitDirection, worldContext.tectonicStrikeWorldUnit, frames);
    const OrogenicReliefPointSample center =
        evaluateOrogenicReliefPoint(unitDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.5 * horizontalFilterWidthMeters, 2.0, 28.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters =
        evaluateOrogenicReliefPoint(eastDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights)
            .reliefMeters;
    const double northReliefMeters =
        evaluateOrogenicReliefPoint(northDirection, worldContext, horizontalFilterWidthMeters, frames, axisWeights)
            .reliefMeters;
    const double slopeGradient = std::hypot((eastReliefMeters - center.reliefMeters) / probeStepMeters,
                                            (northReliefMeters - center.reliefMeters) / probeStepMeters);
    return OrogenicMacroEvaluationSample{
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
        .talusApronWeight = center.talusApronWeight,
        .cirqueBowlWeight = center.cirqueBowlWeight,
        .primaryRidgeFraction = center.primaryRidgeFraction,
        .foliationPhase = center.foliationPhase,
        .couloirConcavity = center.couloirConcavity,
        .buttressExposure = center.buttressExposure,
        .structuralBenchMask = center.structuralBenchMask,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
