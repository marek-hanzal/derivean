#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicReliefPointSample {
    double reliefMeters = 0.0;
    double talusApronWeight = 0.0;
    double cirqueBowlWeight = 0.0;
    double primaryRidgeFraction = 0.0;
    double foliationPhase = 0.5;
};

struct OrogenicMacroEvaluationSample {
    double reliefMeters = 0.0;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
    double talusApronWeight = 0.0;
    double cirqueBowlWeight = 0.0;
    double primaryRidgeFraction = 0.0;
    double foliationPhase = 0.5;
};

[[nodiscard]] inline double computeOrogenicReliefVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double elevationVigor =
        evaluateHermiteSmoothStep(550.0, 2'200.0, sanitizeFiniteDouble(worldContext.elevationMeters));
    const double crustalVigor = evaluateHermiteSmoothStep(
        32'000.0, 48'000.0, sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters));
    const double deformationVigor =
        std::max(evaluateHermiteSmoothStep(0.08, 0.45, sanitizeClampedUnitDouble(worldContext.brittleDamage)),
                 evaluateHermiteSmoothStep(0.01, 0.08, sanitizeNonNegativeDouble(worldContext.localSlopeGradient)));
    return std::clamp(0.35 + 0.65 * std::max(elevationVigor, 0.55 * crustalVigor + 0.45 * deformationVigor), 0.35, 1.0);
}

// Continuous interconnected Swiss Alps / Dolomites fold-belt geomorphology: domain-warped asymmetric thrust spines,
// multi-scale rotated ridged multifractal branching aretes & deep V-valleys (Musgrave et al. 1989; zero washboard
// ripples, zero flat tablelands), Voronoi glacial cirque amphitheaters carving sheer pyramidal horns, and coalescing
// ~33-deg cliff-base talus scree cones.
[[nodiscard]] inline OrogenicReliefPointSample evaluateOrogenicReliefPoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const std::array<double, 6U>& axisWeights) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double primaryWavelengthMeters = 3'600.0;
    constexpr double steepScarpFraction = 0.28;
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double vigor = computeOrogenicReliefVigor(worldContext);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);

    // 3D planet-fixed multi-scale organic domain warp (breaks all regularity & grid alignment).
    const double warpPrimaryX = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, seed ^ 0x5741525031ULL);
    const double warpPrimaryY = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, seed ^ 0x5741525032ULL);
    const double warpPrimaryZ = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, seed ^ 0x5741525033ULL);
    const double warpDetailX = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, seed ^ 0x5741525034ULL);
    const double warpDetailY = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, seed ^ 0x5741525035ULL);
    const double warpDetailZ = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, seed ^ 0x5741525036ULL);
    const core::Vector3Double warpedSurfaceMeters{
        sphereSurfaceMeters.coordinateX + 640.0 * warpPrimaryX + 190.0 * warpDetailX,
        sphereSurfaceMeters.coordinateY + 640.0 * warpPrimaryY + 190.0 * warpDetailY,
        sphereSurfaceMeters.coordinateZ + 640.0 * warpPrimaryZ + 190.0 * warpDetailZ,
    };

    const double nyquistPrimary = evaluateWavelengthNyquistWeight(primaryWavelengthMeters, horizontalFilterWidthMeters);
    const double nyquistRidgeOne = evaluateWavelengthNyquistWeight(1'950.0, horizontalFilterWidthMeters);
    const double nyquistRidgeTwo = evaluateWavelengthNyquistWeight(920.0, horizontalFilterWidthMeters);
    const double nyquistRidgeThree = evaluateWavelengthNyquistWeight(420.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFour = evaluateWavelengthNyquistWeight(195.0, horizontalFilterWidthMeters);
    const double nyquistRidgeFive = evaluateWavelengthNyquistWeight(115.0, horizontalFilterWidthMeters);
    const double nyquistRidgeSix = evaluateWavelengthNyquistWeight(48.0, horizontalFilterWidthMeters);
    const double nyquistCirque = evaluateWavelengthNyquistWeight(1'050.0, horizontalFilterWidthMeters);

    // 1. Asymmetric domain-warped continental thrust-sheet fold belt aligned smoothly with tectonicStrikeWorldUnit.
    double foldSpineFraction = 0.0;
    double regionalEnvelopeMeters = 0.0;
    for (std::size_t frameIndex = 0U; frameIndex < 6U; ++frameIndex) {
        const double weight = axisWeights[frameIndex];
        if (!(weight > 1.0e-4)) {
            continue;
        }
        const OrogenicPlanetaryAxisFrame& frame = frames[frameIndex];
        const double crossMeters =
            planetRadiusMeters *
            std::asin(std::clamp(core::computeDotProduct(unitDirection, frame.crossRidgeAxis), -1.0, 1.0));
        const double meanderMeters = 860.0 * warpPrimaryX + 280.0 * warpDetailY;
        const double foldPhase = wrapUnitIntervalPhase((crossMeters + meanderMeters) / primaryWavelengthMeters);
        foldSpineFraction += weight * evaluateAsymmetricAreteProfile(foldPhase, steepScarpFraction, 1.62);
        regionalEnvelopeMeters +=
            weight * 240.0 * vigor * std::sin(twoPi * (crossMeters / 11'500.0) + frame.phaseOffsetZero);
    }

    // 2. Steep razor-edged rotated 3D ridged multifractal spines, branching spurs, and deep V-shaped glacial valleys.
    const double ridgeOne =
        nyquistRidgeOne > 1.0e-4
            ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[0U], 1'950.0, 1.78, seed ^ 0x524944474531ULL)
            : 0.42;
    const double ridgeTwo = nyquistRidgeTwo > 1.0e-4 ? evaluateSharpRidgedOctave(warpedSurfaceMeters, frames[2U], 920.0,
                                                                                 1.88, seed ^ 0x524944474532ULL)
                                                     : 0.42;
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
        sphereSurfaceMeters.coordinateX + 185.0 * warpDetailZ,
        sphereSurfaceMeters.coordinateY + 185.0 * warpDetailX,
        sphereSurfaceMeters.coordinateZ + 185.0 * warpDetailY,
    };
    const double cirqueBowlRaw =
        nyquistCirque > 1.0e-4 ? evaluateGlacialCirqueBowlFactor(cirquePositionMeters, 1'050.0, seed) : 0.0;
    const double cirqueFlankMask = evaluateHermiteSmoothStep(0.26, 0.60, massifSkeleton) *
                                   (1.0 - 0.30 * evaluateHermiteSmoothStep(0.88, 0.995, massifSkeleton));
    const double cirqueExcavationMeters = -285.0 * vigor * cirqueBowlRaw * cirqueFlankMask * nyquistCirque;

    // Dramatic alpine relief (-620 m deep incised valleys to +1,520 m towering Matterhorn horns -> 45-68 deg rock
    // walls).
    const double rawBedrockReliefMeters =
        regionalEnvelopeMeters +
        vigor * (-640.0 + 960.0 * nyquistPrimary * foldSpineFraction + 840.0 * nyquistRidgeOne * ridgeOne +
                 470.0 * nyquistRidgeTwo * hierarchyOne * (ridgeTwo - 0.22) +
                 230.0 * nyquistRidgeThree * hierarchyTwo * (ridgeThree - 0.26) +
                 94.0 * nyquistRidgeFour * hierarchyThree * (ridgeFour - 0.30) +
                 42.0 * nyquistRidgeFive * hierarchyThree * (ridgeFive - 0.34) +
                 15.0 * nyquistRidgeSix * hierarchyThree * (ridgeSix - 0.36)) +
        cirqueExcavationMeters;

    // 4. Narrow winding glacial valley trough rounding + coalescing cliff-base talus scree cones (zero flat plateaus).
    const double narrowValleyTroughMeters = regionalEnvelopeMeters - 520.0 * vigor;
    const double valleyRoundedReliefMeters =
        evaluatePolynomialSmoothMaximum(rawBedrockReliefMeters, narrowValleyTroughMeters, 68.0);
    const double heightAboveTroughMeters = std::max(0.0, valleyRoundedReliefMeters - narrowValleyTroughMeters);
    const double screeFanNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 290.0, seed ^ 0x534352454531ULL);
    const double lowerCliffBaseWindow = evaluateHermiteSmoothStep(24.0, 160.0, heightAboveTroughMeters) *
                                        (1.0 - evaluateHermiteSmoothStep(290.0, 640.0, heightAboveTroughMeters));
    const double screeApronDepositMeters =
        42.0 * vigor * lowerCliffBaseWindow * (0.45 + 0.55 * screeFanNoise) * nyquistRidgeFour;
    const double finalReliefMeters = valleyRoundedReliefMeters + screeApronDepositMeters;
    const double talusWeight =
        std::clamp(lowerCliffBaseWindow * (0.55 + 0.45 * screeFanNoise) * (1.0 - 0.65 * cirqueBowlRaw), 0.0, 1.0);

    // 5. Dipping structural rock-foliation phase (angled ~24 deg across the massif for crisp banded granite/gneiss).
    const core::Vector3Double rotatedFoliation = rotatePositionIntoAxisFrame(warpedSurfaceMeters, frames[5U]);
    const double foliationWave =
        0.5 + 0.5 * std::sin(twoPi * (rotatedFoliation.coordinateX * 0.0052 + finalReliefMeters * 0.020) +
                             0.85 * std::sin(twoPi * (rotatedFoliation.coordinateY / 220.0)));

    return OrogenicReliefPointSample{
        .reliefMeters = finalReliefMeters,
        .talusApronWeight = talusWeight,
        .cirqueBowlWeight = std::clamp(cirqueBowlRaw * cirqueFlankMask, 0.0, 1.0),
        .primaryRidgeFraction = massifSkeleton,
        .foliationPhase = std::clamp(foliationWave, 0.0, 1.0),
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
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed);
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
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
