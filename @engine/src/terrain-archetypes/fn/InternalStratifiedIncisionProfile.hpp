#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct StratifiedFaceIncisionSample {
    double combinedWallCoordinate = 1.0;
    double trunkWallCoordinate = 1.0;
};

[[nodiscard]] inline double computeStratifiedIncisionVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double sedimentThicknessMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
                                           sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
                                           sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentVigor = evaluateHermiteSmoothStep(20.0, 260.0, sedimentThicknessMeters);
    const double elevationVigor =
        evaluateHermiteSmoothStep(150.0, 1'100.0, sanitizeFiniteDouble(worldContext.elevationMeters, 0.0));
    const double lithificationVigor =
        evaluateHermiteSmoothStep(0.35, 0.85, sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction));
    return std::clamp(0.82 + 0.28 * (0.45 * sedimentVigor + 0.35 * elevationVigor + 0.20 * lithificationVigor), 0.82,
                      1.12);
}

[[nodiscard]] inline double computeWrappedPeriodicOffsetMeters(double coordinateMeters, double spacingMeters) noexcept {
    const double cycle = coordinateMeters / spacingMeters;
    return (cycle - std::floor(cycle + 0.5)) * spacingMeters;
}

// Piecewise-smooth differential-erosion cliff-and-bench staircase mapping normalized wall coordinate u in [0..1]
// (0 = incised basal channel floor, 1 = flat caprock plateau rim) to vertical depth below caprock rim [m].
[[nodiscard]] inline double evaluateStratifiedDifferentialErosionDepthMeters(double normalizedWallCoordinate,
                                                                             double stepCrispness,
                                                                             double totalIncisionDepthMeters) noexcept {
    const double clampedWall = std::clamp(normalizedWallCoordinate, 0.0, 1.0);
    // 1. Basal crystalline basement gorge walls (u: 0.044 -> 0.155, +148 m; flat continuous channel floor for u <
    // 0.044).
    const double basementLowerRise = 70.0 * evaluateHermiteSmoothStep(0.044, 0.098, clampedWall);
    const double basementUpperRise = 78.0 * evaluateHermiteSmoothStep(0.102, 0.155, clampedWall);
    // 2. Broad basal shale terrace bench with crisp lower sandstone brink lip (u: 0.155 -> 0.365, +74 m).
    const double basalBrinkLipRise = 20.0 * evaluateHermiteSmoothStep(0.155, 0.182, clampedWall);
    const double broadShaleBenchRise = 54.0 * evaluateHermiteSmoothStep(0.182, 0.365, clampedWall);
    // 3. Towering sheer middle carbonate escarpment precipice (u: 0.365 -> 0.472, +142 m, ~54-60 deg sheer face).
    const double majorCarbonateCliffRise = 142.0 * evaluateHermiteSmoothStep(0.368, 0.468, clampedWall);
    // 4. Three-tier alternating redbed sandstone cliff ledges and dusty shale benches (u: 0.472 -> 0.770, +134 m).
    const double middleBenchOneRise = 14.0 * evaluateHermiteSmoothStep(0.472, 0.534, clampedWall);
    const double middleCliffOneRise = 31.0 * evaluateHermiteSmoothStep(0.534, 0.574, clampedWall);
    const double middleBenchTwoRise = 14.0 * evaluateHermiteSmoothStep(0.574, 0.634, clampedWall);
    const double middleCliffTwoRise = 31.0 * evaluateHermiteSmoothStep(0.634, 0.674, clampedWall);
    const double middleBenchThreeRise = 16.0 * evaluateHermiteSmoothStep(0.674, 0.732, clampedWall);
    const double middleCliffThreeRise = 28.0 * evaluateHermiteSmoothStep(0.732, 0.770, clampedWall);
    // 5. Upper pale quartz-sandstone & caprock carbonate rim cliffs (u: 0.770 -> 0.902, +87 m).
    const double upperSandstoneCliffRise = 44.0 * evaluateHermiteSmoothStep(0.770, 0.820, clampedWall);
    const double upperIntermediateSlopeRise = 14.0 * evaluateHermiteSmoothStep(0.820, 0.860, clampedWall);
    const double upperCaprockRimCliffRise = 29.0 * evaluateHermiteSmoothStep(0.860, 0.902, clampedWall);

    const double staircaseHeightMeters =
        basementLowerRise + basementUpperRise + basalBrinkLipRise + broadShaleBenchRise + majorCarbonateCliffRise +
        middleBenchOneRise + middleCliffOneRise + middleBenchTwoRise + middleCliffTwoRise + middleBenchThreeRise +
        middleCliffThreeRise + upperSandstoneCliffRise + upperIntermediateSlopeRise + upperCaprockRimCliffRise;
    const double staircaseFraction = std::clamp(staircaseHeightMeters / 585.0, 0.0, 1.0);
    const double smoothHorizonFraction = evaluateHermiteSmoothStep(0.035, 0.902, clampedWall);
    const double blendedHeightFraction =
        std::lerp(smoothHorizonFraction, staircaseFraction, std::clamp(stepCrispness, 0.0, 1.0));
    return totalIncisionDepthMeters * (1.0 - blendedHeightFraction);
}

// Evaluates one planet-fixed projection face: meandering trunk incision with swelling amphitheaters, two intersecting
// oblique monotonically-drained dendritic tributary sets (carving isolated flat-topped stepped outliers with ZERO
// closed sinkholes), and Nyquist-gated secondary headward alcove notches.
[[nodiscard]] inline StratifiedFaceIncisionSample evaluateStratifiedIncisionFace(
    double axisOneMeters, double axisTwoMeters, const core::Vector3Double& warpedSurfaceMeters,
    double horizontalFilterWidthMeters, std::uint64_t faceSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double trunkSpacingMeters = 8'200.0;
    constexpr double tributarySpacingOneMeters = 2'550.0;
    constexpr double tributarySpacingTwoMeters = 2'180.0;
    constexpr double secondaryAlcoveSpacingMeters = 960.0;

    const std::uint64_t phaseHashOne = mixSplitMix64Bits(faceSeed ^ 0x535452415431ULL);
    const std::uint64_t phaseHashTwo = mixSplitMix64Bits(phaseHashOne ^ 0x535452415432ULL);
    const std::uint64_t phaseHashThree = mixSplitMix64Bits(phaseHashTwo ^ 0x535452415433ULL);
    const double phaseZero = twoPi * convertBitsToUnitDouble(phaseHashOne);
    const double phaseOne = twoPi * convertBitsToUnitDouble(phaseHashTwo);
    const double phaseTwo = twoPi * convertBitsToUnitDouble(phaseHashThree);

    const double warpCoarse = evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 4'200.0, faceSeed ^ 0x57525031ULL);
    const double warpMediumOne =
        evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 1'650.0, faceSeed ^ 0x57525032ULL);
    const double warpMediumTwo =
        evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 1'380.0, faceSeed ^ 0x57525033ULL);
    const double warpFineOne = evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 540.0, faceSeed ^ 0x57525034ULL);
    const double warpFineTwo = evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 480.0, faceSeed ^ 0x57525035ULL);

    const double meanderDisplacementMeters = 1'420.0 * std::sin(twoPi * (axisTwoMeters / 9'800.0) + phaseZero) +
                                             620.0 * std::sin(twoPi * (axisTwoMeters / 4'500.0) + phaseOne) +
                                             240.0 * std::sin(twoPi * (axisTwoMeters / 2'100.0) + phaseTwo) +
                                             480.0 * warpCoarse + 150.0 * warpMediumOne;

    const double signedTrunkOffsetMeters =
        computeWrappedPeriodicOffsetMeters(axisOneMeters + meanderDisplacementMeters, trunkSpacingMeters);
    const double rawTrunkDistanceMeters = std::abs(signedTrunkOffsetMeters);
    const double trunkHalfWidthMeters = 1'240.0 + 360.0 * warpMediumTwo;
    const double trunkWallCoordinate = rawTrunkDistanceMeters / trunkHalfWidthMeters;

    // Two oblique dendritic tributary sets (+58 deg and -54 deg) monotonically draining downhill into the trunk so
    // intersecting tributaries carve monumental amphitheaters and detach stepped flat-topped outliers cleanly.
    const double curvedCrossCoordinate = axisOneMeters + 0.30 * meanderDisplacementMeters;
    const double obliqueAxisOneMeters =
        0.53 * curvedCrossCoordinate + 0.848 * axisTwoMeters + 310.0 * warpMediumTwo + 110.0 * warpFineOne;
    const double obliqueAxisTwoMeters =
        -0.59 * curvedCrossCoordinate + 0.807 * axisTwoMeters + 290.0 * warpMediumOne + 105.0 * warpFineTwo;

    const double tributaryHalfWidthOneMeters = 520.0 + 105.0 * warpFineOne;
    const double tributaryHalfWidthTwoMeters = 460.0 + 95.0 * warpFineTwo;
    const double tributaryReachOneMeters = 2'750.0 + 620.0 * warpCoarse;
    const double tributaryReachTwoMeters = 2'350.0 + 540.0 * warpMediumOne;

    const double headwardLiftOne =
        0.10 + 0.96 * evaluateHermiteSmoothStep(620.0, tributaryReachOneMeters, rawTrunkDistanceMeters);
    const double headwardLiftTwo =
        0.18 + 0.92 * evaluateHermiteSmoothStep(560.0, tributaryReachTwoMeters, rawTrunkDistanceMeters);

    const double distanceOneMeters =
        std::abs(computeWrappedPeriodicOffsetMeters(obliqueAxisOneMeters, tributarySpacingOneMeters));
    const double distanceTwoMeters =
        std::abs(computeWrappedPeriodicOffsetMeters(obliqueAxisTwoMeters, tributarySpacingTwoMeters));
    const double tributaryOneWall = std::hypot(distanceOneMeters / tributaryHalfWidthOneMeters, headwardLiftOne);
    const double tributaryTwoWall = std::hypot(distanceTwoMeters / tributaryHalfWidthTwoMeters, headwardLiftTwo);

    double combinedWall = evaluatePolynomialSmoothMinimum(trunkWallCoordinate, tributaryOneWall, 0.11);
    combinedWall = evaluatePolynomialSmoothMinimum(combinedWall, tributaryTwoWall, 0.11);

    // Secondary crisp re-entrant alcove gullies scalloping the upper/middle cliffs (Nyquist-gated cleanly).
    const double nyquistAlcove = evaluateWavelengthNyquistWeight(380.0, horizontalFilterWidthMeters);
    if (nyquistAlcove > 1.0e-4) {
        const double alcoveCoordinateMeters =
            0.78 * axisOneMeters - 0.625 * axisTwoMeters + 150.0 * warpMediumTwo + 70.0 * warpFineTwo;
        const double alcoveDistanceMeters =
            std::abs(computeWrappedPeriodicOffsetMeters(alcoveCoordinateMeters, secondaryAlcoveSpacingMeters));
        const double alcoveHeadwardLift =
            0.29 + 0.84 * evaluateHermiteSmoothStep(580.0, 2'100.0, rawTrunkDistanceMeters);
        const double alcoveWall = std::hypot(alcoveDistanceMeters / 220.0, alcoveHeadwardLift);
        const double notchedWall = evaluatePolynomialSmoothMinimum(combinedWall, alcoveWall, 0.08);
        combinedWall = std::lerp(combinedWall, notchedWall, nyquistAlcove);
    }

    return StratifiedFaceIncisionSample{
        .combinedWallCoordinate = combinedWall,
        .trunkWallCoordinate = trunkWallCoordinate,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
