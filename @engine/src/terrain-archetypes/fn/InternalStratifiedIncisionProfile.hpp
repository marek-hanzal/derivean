#pragma once

#include "fast-mathematics/fn/FastSineCosine.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct StratifiedFaceIncisionSample {
    double combinedWallCoordinate = 1.0;
    double trunkWallCoordinate = 1.0;
    double trunkNarrowingFactor = 0.0;
    double rapidRiffleSurge = 0.0;
    double downstreamAxisOne = 0.0;
    double downstreamAxisTwo = 1.0;
};

[[nodiscard]] inline double computeStratifiedIncisionVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double sedimentThicknessMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters) +
                                           sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters) +
                                           sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentVigor = evaluateHermiteSmoothStep(20.0, 260.0, sedimentThicknessMeters);
    const double elevationVigor =
        evaluateHermiteSmoothStep(150.0, 1'100.0, computeElevationAboveSeaLevelMeters(worldContext));
    const double lithificationVigor =
        evaluateHermiteSmoothStep(0.35, 0.85, sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction));
    return std::clamp(0.82 + 0.28 * (0.45 * sedimentVigor + 0.35 * elevationVigor + 0.20 * lithificationVigor), 0.82,
                      1.12);
}

// Local landform exception: multi-formation staircase wall-to-depth profile coupling differential bed competence
// directly to incised gorge wall coordinates without introducing closed sinkholes across dendritic tributaries.

// Piecewise-smooth differential-erosion cliff-and-bench staircase mapping normalized wall coordinate u in [0..1]
// (0 = incised basal channel floor, 1 = flat caprock plateau rim) to vertical depth below caprock rim [m].
[[nodiscard]] inline double evaluateStratifiedDifferentialErosionDepthMeters(double normalizedWallCoordinate,
                                                                             double stepCrispness,
                                                                             double totalIncisionDepthMeters) noexcept {
    const double clampedWall = std::clamp(normalizedWallCoordinate, 0.0, 1.0);
    // 1. Basal crystalline basement gorge walls with gently beveled upper brink radius (u: 0.044 -> 0.156, +144 m;
    //    flat continuous channel floor for u < 0.044).
    const double basementLowerRise = 70.0 * evaluateHermiteSmoothStep(0.044, 0.096, clampedWall);
    const double basementUpperRise = 74.0 * evaluateHermiteSmoothStep(0.092, 0.156, clampedWall);
    // 2. Broad basal shale terrace bench with softly rounded lower sandstone brink bevel (u: 0.144 -> 0.370, +78 m)
    //    preventing grid-diagonal sawtooth aliasing along steep inner-gorge lips.
    const double basalBrinkLipRise = 26.0 * evaluateHermiteSmoothStep(0.144, 0.196, clampedWall);
    const double broadShaleBenchRise = 52.0 * evaluateHermiteSmoothStep(0.180, 0.370, clampedWall);
    // 3. Towering sheer middle carbonate escarpment precipice (u: 0.372 -> 0.448, +144 m, ~62-68 deg sheer face).
    const double majorCarbonateCliffRise = 144.0 * evaluateHermiteSmoothStep(0.372, 0.448, clampedWall);
    // 4. Three-tier alternating redbed sandstone cliff ledges and flatter stepped shale benches (u: 0.450 -> 0.766,
    // +132 m).
    const double middleBenchOneRise = 11.0 * evaluateHermiteSmoothStep(0.450, 0.532, clampedWall);
    const double middleCliffOneRise = 34.0 * evaluateHermiteSmoothStep(0.532, 0.558, clampedWall);
    const double middleBenchTwoRise = 11.0 * evaluateHermiteSmoothStep(0.560, 0.638, clampedWall);
    const double middleCliffTwoRise = 34.0 * evaluateHermiteSmoothStep(0.638, 0.664, clampedWall);
    const double middleBenchThreeRise = 12.0 * evaluateHermiteSmoothStep(0.666, 0.740, clampedWall);
    const double middleCliffThreeRise = 30.0 * evaluateHermiteSmoothStep(0.740, 0.766, clampedWall);
    // 5. Upper pale quartz-sandstone & weathered caprock carbonate rim cliffs with rounded rim brink bevel (u:
    //    0.764 -> 0.922, +87 m; flat caprock plateau top for u >= 0.926).
    const double upperSandstoneCliffRise = 46.0 * evaluateHermiteSmoothStep(0.764, 0.812, clampedWall);
    const double upperIntermediateSlopeRise = 10.0 * evaluateHermiteSmoothStep(0.808, 0.866, clampedWall);
    const double upperCaprockRimCliffRise = 31.0 * evaluateHermiteSmoothStep(0.858, 0.922, clampedWall);

    const double staircaseHeightMeters =
        basementLowerRise + basementUpperRise + basalBrinkLipRise + broadShaleBenchRise + majorCarbonateCliffRise +
        middleBenchOneRise + middleCliffOneRise + middleBenchTwoRise + middleCliffTwoRise + middleBenchThreeRise +
        middleCliffThreeRise + upperSandstoneCliffRise + upperIntermediateSlopeRise + upperCaprockRimCliffRise;
    const double staircaseFraction = std::clamp(staircaseHeightMeters / 585.0, 0.0, 1.0);
    const double smoothHorizonFraction = evaluateHermiteSmoothStep(0.035, 0.926, clampedWall);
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

    const std::array<double, 4U> meanderPhases{
        twoPi * (axisTwoMeters / 9'800.0) + phaseZero,
        twoPi * (axisTwoMeters / 4'500.0) + phaseOne,
        twoPi * (axisTwoMeters / 2'100.0) + phaseTwo,
        twoPi * (axisTwoMeters / 165.0) + 2.4 * warpFineOne,
    };
    std::array<double, 4U> meanderSines{};
    std::array<double, 4U> meanderCosines{};
    fastMathematics::evaluateFastSineCosineBatch(meanderPhases.data(), meanderSines.data(), meanderCosines.data(),
                                                 meanderPhases.size());
    const double meanderDisplacementMeters = 1'420.0 * meanderSines[0U] + 620.0 * meanderSines[1U] +
                                             240.0 * meanderSines[2U] + 480.0 * warpCoarse + 150.0 * warpMediumOne;
    const double meanderDerivativeAlongAxisTwo = 1'420.0 * (twoPi / 9'800.0) * meanderCosines[0U] +
                                                 620.0 * (twoPi / 4'500.0) * meanderCosines[1U] +
                                                 240.0 * (twoPi / 2'100.0) * meanderCosines[2U];

    const double signedTrunkOffsetMeters =
        computePeriodicWrappedOffsetMeters(axisOneMeters + meanderDisplacementMeters, trunkSpacingMeters);
    const double rawTrunkDistanceMeters = std::abs(signedTrunkOffsetMeters);
    const double trunkHalfWidthMeters = 1'240.0 + 360.0 * warpMediumTwo;
    const double trunkWallCoordinate = rawTrunkDistanceMeters / trunkHalfWidthMeters;
    const double trunkNarrowingFactor = 1.0 - evaluateHermiteSmoothStep(960.0, 1'480.0, trunkHalfWidthMeters);
    const double rapidRiffleSurge = evaluateHermiteSmoothStep(0.64, 0.96, 0.5 + 0.5 * meanderSines[3U]);
    const double downstreamAxisOneRaw = -meanderDerivativeAlongAxisTwo;
    const double downstreamLength = std::hypot(downstreamAxisOneRaw, 1.0);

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
        std::abs(computePeriodicWrappedOffsetMeters(obliqueAxisOneMeters, tributarySpacingOneMeters));
    const double distanceTwoMeters =
        std::abs(computePeriodicWrappedOffsetMeters(obliqueAxisTwoMeters, tributarySpacingTwoMeters));
    const double tributaryOneWall = std::hypot(distanceOneMeters / tributaryHalfWidthOneMeters, headwardLiftOne);
    const double tributaryTwoWall = std::hypot(distanceTwoMeters / tributaryHalfWidthTwoMeters, headwardLiftTwo);

    double combinedWall = evaluatePolynomialSmoothMinimum(trunkWallCoordinate, tributaryOneWall, 0.11);
    combinedWall = evaluatePolynomialSmoothMinimum(combinedWall, tributaryTwoWall, 0.11);

    // Secondary crisp re-entrant dendritic side gorges scalloping the upper rim plateau into jagged promontories and
    // amphitheaters instead of straight parallel walls (Nyquist-gated cleanly).
    const double nyquistAlcove = evaluateMacroSilhouetteNyquistWeight(340.0, horizontalFilterWidthMeters);
    if (nyquistAlcove > 1.0e-4) {
        const double primarySideGorgeCoordinateMeters =
            0.78 * axisOneMeters - 0.625 * axisTwoMeters + 185.0 * warpMediumTwo + 88.0 * warpFineTwo;
        const double primarySideGorgeDistanceMeters = std::abs(
            computePeriodicWrappedOffsetMeters(primarySideGorgeCoordinateMeters, secondaryAlcoveSpacingMeters));
        const double primarySideGorgeLift =
            0.18 + 0.84 * evaluateHermiteSmoothStep(460.0, 2'750.0, rawTrunkDistanceMeters);
        const double primarySideGorgeWall = std::hypot(primarySideGorgeDistanceMeters / 255.0, primarySideGorgeLift);

        constexpr double tertiarySideGorgeSpacingMeters = 640.0;
        const double crossSideGorgeCoordinateMeters =
            -0.36 * axisOneMeters + 0.933 * axisTwoMeters + 140.0 * warpMediumOne + 72.0 * warpFineOne;
        const double crossSideGorgeDistanceMeters = std::abs(
            computePeriodicWrappedOffsetMeters(crossSideGorgeCoordinateMeters, tertiarySideGorgeSpacingMeters));
        const double crossSideGorgeLift =
            0.28 + 0.75 * evaluateHermiteSmoothStep(480.0, 2'400.0, rawTrunkDistanceMeters);
        const double crossSideGorgeWall = std::hypot(crossSideGorgeDistanceMeters / 185.0, crossSideGorgeLift);

        double notchedWall = evaluatePolynomialSmoothMinimum(combinedWall, primarySideGorgeWall, 0.088);
        notchedWall = evaluatePolynomialSmoothMinimum(notchedWall, crossSideGorgeWall, 0.078);
        combinedWall = std::lerp(combinedWall, notchedWall, nyquistAlcove);
    }

    // Shallow sinuous rim-draining dry-wash gullies (strictly within ~450 m of the rim -> zero far-plateau X-trenches)
    // plus broad gently-dipping stepped limestone caprock cuesta shelves (2..5 m relief -> zero closed potholes).
    const double nyquistRimWash = evaluateMacroSilhouetteNyquistWeight(260.0, horizontalFilterWidthMeters);
    if (nyquistRimWash > 1.0e-4 && combinedWall > 0.78) {
        const double plateauProximityGate = evaluateHermiteSmoothStep(0.80, 0.92, combinedWall);
        constexpr double rimWashSpacingMeters = 430.0;
        const double rimWashCoordinateMeters =
            0.71 * axisOneMeters + 0.704 * axisTwoMeters + 165.0 * warpMediumOne + 72.0 * warpFineOne;
        const double rimWashDistanceMeters =
            std::abs(computePeriodicWrappedOffsetMeters(rimWashCoordinateMeters, rimWashSpacingMeters));
        const double rimWashLift = 0.892 + 0.056 * evaluateHermiteSmoothStep(0.86, 1.24, combinedWall);
        const double rimWashWall = std::hypot(rimWashDistanceMeters / 68.0, rimWashLift);
        const double washedWall = evaluatePolynomialSmoothMinimum(combinedWall, rimWashWall, 0.024);

        // Broad warped limestone pavement cuesta terraces dipping gently toward the rim (zero isolated bowl pits!).
        constexpr double cuestaBandWavelengthMeters = 920.0;
        const double cuestaDipCoordinateMeters = 0.62 * axisOneMeters - 0.785 * axisTwoMeters + 260.0 * warpCoarse +
                                                 120.0 * warpMediumTwo + 45.0 * warpFineTwo;
        const double cuestaPhase =
            0.5 + 0.5 * std::sin(twoPi * (cuestaDipCoordinateMeters / cuestaBandWavelengthMeters));
        const double limestonePavementStep = 0.52 * evaluateHermiteSmoothStep(0.22, 0.36, cuestaPhase) +
                                             0.48 * evaluateHermiteSmoothStep(0.66, 0.80, cuestaPhase);
        const double pavementBenchWall = 0.905 + 0.032 * limestonePavementStep;
        const double sculptedPlateauWall = evaluatePolynomialSmoothMinimum(washedWall, pavementBenchWall, 0.016);
        combinedWall = std::lerp(combinedWall, sculptedPlateauWall, nyquistRimWash * plateauProximityGate);
    }

    return StratifiedFaceIncisionSample{
        .combinedWallCoordinate = combinedWall,
        .trunkWallCoordinate = trunkWallCoordinate,
        .trunkNarrowingFactor = trunkNarrowingFactor,
        .rapidRiffleSurge = rapidRiffleSurge,
        .downstreamAxisOne = downstreamAxisOneRaw / downstreamLength,
        .downstreamAxisTwo = 1.0 / downstreamLength,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
