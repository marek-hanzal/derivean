#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGlacialCrevasseField.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct GlacialTroughFaceSample {
    double combinedWallCoordinate = 1.5;
    double trunkWallCoordinate = 1.5;
    double medialMoraineWeight = 0.0;
    double medialMoraineHeightMeters = 0.0;
    double lateralMoraineWeight = 0.0;
    double lateralMoraineHeightMeters = 0.0;
    double crevasseDepthMeters = 0.0;
    double crevasseDepthFraction = 0.0;
    double crevasseRimWeight = 0.0;
    double ogiveBlueIceFraction = 0.0;
    double ogiveWaveMeters = 0.0;
    double confluenceWeight = 0.0;
};

[[nodiscard]] inline double computeGlacialCryosphereVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double temperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double coldVigor = 1.0 - evaluateHermiteSmoothStep(245.0, 273.0, temperatureKelvin);
    const double iceCoverVigor =
        evaluateHermiteSmoothStep(0.15, 0.85, sanitizeClampedUnitDouble(worldContext.surfaceIceFraction));
    const double erosionVigor =
        evaluateHermiteSmoothStep(0.5, 220.0, sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters));
    const double snowMassVigor = evaluateHermiteSmoothStep(
        240.0, 8'000.0, sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter));
    const double combinedVigor = 0.30 * coldVigor + 0.30 * std::max(iceCoverVigor, snowMassVigor) + 0.40 * erosionVigor;
    return std::clamp(0.86 + 0.26 * combinedVigor, 0.86, 1.12);
}

// Local landform exception: coupled U-trough + converging oblique tributaries + non-crossing medial/lateral moraines.

// Evaluates one planet-fixed projection face: sweeping U-shaped main glacial outlet trough, two oblique converging
// tributary feeder glaciers (+48 deg / -44 deg), seamless non-crossing dark medial & lateral moraines, and crevasses.
[[nodiscard]] inline GlacialTroughFaceSample evaluateGlacialTroughFace(double axisOneMeters, double axisTwoMeters,
                                                                       const core::Vector3Double& sphereSurfaceMeters,
                                                                       double horizontalFilterWidthMeters,
                                                                       std::uint64_t faceSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double trunkSpacingMeters = 8'400.0;
    constexpr double tributarySpacingOneMeters = 4'200.0;
    constexpr double tributarySpacingTwoMeters = 3'900.0;

    const std::uint64_t phaseHashOne = mixSplitMix64Bits(faceSeed ^ 0x474C414331ULL);
    const std::uint64_t phaseHashTwo = mixSplitMix64Bits(phaseHashOne ^ 0x474C414332ULL);
    const std::uint64_t phaseHashThree = mixSplitMix64Bits(phaseHashTwo ^ 0x474C414333ULL);
    const double phaseZero = twoPi * convertBitsToUnitDouble(phaseHashOne);
    const double phaseOne = twoPi * convertBitsToUnitDouble(phaseHashTwo);
    const double phaseTwo = twoPi * convertBitsToUnitDouble(phaseHashThree);

    const double warpCoarse =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 4'600.0, faceSeed ^ 0x4757525031ULL);
    const double warpMediumOne =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'850.0, faceSeed ^ 0x4757525032ULL);
    const double warpMediumTwo =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'480.0, faceSeed ^ 0x4757525033ULL);
    const double warpFineOne = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 420.0, faceSeed ^ 0x4757525034ULL);
    const double warpFineTwo = evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 290.0, faceSeed ^ 0x4757525035ULL);
    const double crevasseZoneNoise =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 620.0, faceSeed ^ 0x435245565AULL);
    const double seracBreakNoise =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 76.0, faceSeed ^ 0x534552414331ULL);
    const double moraineHummockNoise =
        0.5 + 0.5 * evaluateWavelengthNyquistWeight(85.0, horizontalFilterWidthMeters) *
                  evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 85.0, faceSeed ^ 0x4D4F524149ULL);

    const double meanderMeters = 1'240.0 * std::sin(twoPi * (axisTwoMeters / 11'200.0) + phaseZero) +
                                 450.0 * std::sin(twoPi * (axisTwoMeters / 5'100.0) + phaseOne) + 340.0 * warpCoarse +
                                 115.0 * warpMediumOne;
    const double signedTrunkMeters =
        computePeriodicWrappedOffsetMeters(axisOneMeters + meanderMeters, trunkSpacingMeters);
    const double trunkHalfWidthMeters = 1'120.0 + 160.0 * warpMediumOne;
    const double trunkSignedCoordinate = signedTrunkMeters / trunkHalfWidthMeters;
    const double trunkWallCoordinate = std::abs(trunkSignedCoordinate);

    // Two oblique converging tributary feeder glaciers (+48 deg and -44 deg) feeding seamlessly into the main trunk.
    const double curvedCrossMeters = axisOneMeters + 0.36 * meanderMeters;
    const double tributaryOneCrossMeters =
        0.6691 * curvedCrossMeters + 0.7431 * axisTwoMeters + 245.0 * warpMediumTwo + 75.0 * warpFineOne;
    const double tributaryOneAlongMeters = -0.7431 * curvedCrossMeters + 0.6691 * axisTwoMeters;
    const double tributaryTwoCrossMeters =
        -0.7193 * curvedCrossMeters + 0.6947 * axisTwoMeters + 225.0 * warpMediumOne + 70.0 * warpFineTwo;
    const double tributaryTwoAlongMeters = 0.6947 * curvedCrossMeters + 0.7193 * axisTwoMeters;

    const double tributaryOneSignedMeters =
        computePeriodicWrappedOffsetMeters(tributaryOneCrossMeters, tributarySpacingOneMeters);
    const double tributaryTwoSignedMeters =
        computePeriodicWrappedOffsetMeters(tributaryTwoCrossMeters, tributarySpacingTwoMeters);
    const double tributaryOneHalfWidthMeters = 580.0 + 85.0 * warpFineOne;
    const double tributaryTwoHalfWidthMeters = 520.0 + 75.0 * warpFineTwo;
    const double tributaryOneSigned = tributaryOneSignedMeters / tributaryOneHalfWidthMeters;
    const double tributaryTwoSigned = tributaryTwoSignedMeters / tributaryTwoHalfWidthMeters;

    const double rawTrunkDistanceMeters = std::abs(signedTrunkMeters);
    const double headwardLiftOne = 0.06 + 0.90 * evaluateHermiteSmoothStep(1'100.0, 3'750.0, rawTrunkDistanceMeters);
    const double headwardLiftTwo = 0.08 + 0.90 * evaluateHermiteSmoothStep(1'050.0, 3'450.0, rawTrunkDistanceMeters);
    const double tributaryOneWall = std::hypot(std::abs(tributaryOneSigned), headwardLiftOne);
    const double tributaryTwoWall = std::hypot(std::abs(tributaryTwoSigned), headwardLiftTwo);

    double combinedWall = evaluatePolynomialSmoothMinimum(trunkWallCoordinate, tributaryOneWall, 0.14);
    combinedWall = evaluatePolynomialSmoothMinimum(combinedWall, tributaryTwoWall, 0.14);

    // Band-A/B watertight wide sinuous medial moraines with cross-section-conserving geometric filtering so moraine
    // ridges never collapse to zero at coarse filter widths and sprout during approach.
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const auto evaluateAreaPreservingMoraineHeight = [&](double offsetMeters, double baseHalfWidthMeters,
                                                         double baseHeightMeters) noexcept -> double {
        const double effectiveHalfWidthMeters = std::hypot(baseHalfWidthMeters, 0.70 * safeFilterWidthMeters);
        return baseHeightMeters * (baseHalfWidthMeters / effectiveHalfWidthMeters) *
               evaluateMoraineRidgeProfile(offsetMeters, effectiveHalfWidthMeters);
    };
    const double trunkTongueGate = 1.0 - evaluateHermiteSmoothStep(0.66, 0.76, trunkWallCoordinate);
    const double centerTargetOne =
        0.04 + 0.078 * std::sin(twoPi * (axisTwoMeters / 4'500.0) + phaseOne) + 0.036 * warpMediumOne;
    const double centerTargetTwo =
        -0.31 + 0.068 * std::cos(twoPi * (axisTwoMeters / 3'900.0) + phaseTwo) + 0.032 * warpMediumTwo;
    const double offsetOneMeters = (trunkSignedCoordinate - centerTargetOne) * trunkHalfWidthMeters;
    const double offsetTwoMeters = (trunkSignedCoordinate - centerTargetTwo) * trunkHalfWidthMeters;

    const double ribbonOneHalfWidthOptical = std::hypot(64.0, 0.90 * safeFilterWidthMeters);
    const double ribbonTwoHalfWidthOptical = std::hypot(52.0, 0.90 * safeFilterWidthMeters);
    const double ribbonOneOpticalProfile = evaluateMoraineRidgeProfile(offsetOneMeters, ribbonOneHalfWidthOptical) *
                                           std::clamp(std::sqrt(64.0 / ribbonOneHalfWidthOptical), 0.55, 1.0);
    const double ribbonTwoOpticalProfile = evaluateMoraineRidgeProfile(offsetTwoMeters, ribbonTwoHalfWidthOptical) *
                                           std::clamp(std::sqrt(52.0 / ribbonTwoHalfWidthOptical), 0.55, 1.0);

    // Tributary centerline moraines smoothly terminate at the main trunk boundary so feeder moraines NEVER form an X!
    const double outsideTrunkInterior = evaluateHermiteSmoothStep(0.76, 1.04, trunkWallCoordinate);
    const double tributaryOneOffsetMeters =
        tributaryOneSignedMeters - 28.0 * std::sin(twoPi * tributaryOneAlongMeters / 2'800.0);
    const double tributaryTwoOffsetMeters =
        tributaryTwoSignedMeters + 26.0 * std::cos(twoPi * tributaryTwoAlongMeters / 2'600.0);
    const double tributaryOneGate =
        outsideTrunkInterior * (1.0 - evaluateHermiteSmoothStep(0.60, 0.76, tributaryOneWall));
    const double tributaryTwoGate =
        outsideTrunkInterior * (1.0 - evaluateHermiteSmoothStep(0.60, 0.76, tributaryTwoWall));
    const double tributaryOneHalfWidthOptical = std::hypot(52.0, 0.90 * safeFilterWidthMeters);
    const double tributaryTwoHalfWidthOptical = std::hypot(48.0, 0.90 * safeFilterWidthMeters);
    const double tributaryOneOpticalProfile =
        tributaryOneGate * evaluateMoraineRidgeProfile(tributaryOneOffsetMeters, tributaryOneHalfWidthOptical) *
        std::clamp(std::sqrt(52.0 / tributaryOneHalfWidthOptical), 0.55, 1.0);
    const double tributaryTwoOpticalProfile =
        tributaryTwoGate * evaluateMoraineRidgeProfile(tributaryTwoOffsetMeters, tributaryTwoHalfWidthOptical) *
        std::clamp(std::sqrt(48.0 / tributaryTwoHalfWidthOptical), 0.55, 1.0);

    const double rawMedialWeight =
        std::max({trunkTongueGate * ribbonOneOpticalProfile, trunkTongueGate * ribbonTwoOpticalProfile,
                  0.92 * tributaryOneOpticalProfile, 0.90 * tributaryTwoOpticalProfile});
    const double hummockModulation = 0.84 + 0.16 * moraineHummockNoise;
    const double rawMedialHeightMeters =
        std::max({trunkTongueGate * evaluateAreaPreservingMoraineHeight(offsetOneMeters, 64.0, 13.5),
                  trunkTongueGate * evaluateAreaPreservingMoraineHeight(offsetTwoMeters, 52.0, 10.5),
                  tributaryOneGate * evaluateAreaPreservingMoraineHeight(tributaryOneOffsetMeters, 52.0, 9.5),
                  tributaryTwoGate * evaluateAreaPreservingMoraineHeight(tributaryTwoOffsetMeters, 48.0, 8.8)}) *
        hummockModulation;

    // Continuous dark lateral moraine ridges hugging both outer margins at u ~ 0.83 (watertight across Band A -> B).
    const double lateralTarget = 0.835 + 0.018 * warpFineTwo;
    const double lateralOffsetMeters = (combinedWall - lateralTarget) * trunkHalfWidthMeters;
    const double lateralHalfWidthOptical = std::hypot(76.0, 0.90 * safeFilterWidthMeters);
    const double lateralOpticalProfile = evaluateMoraineRidgeProfile(lateralOffsetMeters, lateralHalfWidthOptical) *
                                         std::clamp(std::sqrt(76.0 / lateralHalfWidthOptical), 0.58, 1.0);
    const double lateralHeightMeters =
        evaluateAreaPreservingMoraineHeight(lateralOffsetMeters, 76.0, 20.0) * hummockModulation;

    // Evaluate arcuate/chevron crevasses on main glacier and converging tributaries; suppress directly under moraines.
    const GlacialCrevasseEvaluation trunkCrevasses = evaluateGlacialStreamCrevasseField(
        trunkSignedCoordinate, signedTrunkMeters, axisTwoMeters, horizontalFilterWidthMeters, warpMediumTwo,
        warpFineOne, crevasseZoneNoise, seracBreakNoise);
    const double tributaryOneActive = 1.0 - evaluateHermiteSmoothStep(0.64, 0.78, tributaryOneWall);
    const double tributaryTwoActive = 1.0 - evaluateHermiteSmoothStep(0.64, 0.78, tributaryTwoWall);
    const GlacialCrevasseEvaluation tributaryOneCrevasses =
        tributaryOneActive > 1.0e-4
            ? evaluateGlacialStreamCrevasseField(tributaryOneSigned, tributaryOneSignedMeters, tributaryOneAlongMeters,
                                                 horizontalFilterWidthMeters, warpMediumOne, warpFineTwo,
                                                 -crevasseZoneNoise, -seracBreakNoise)
            : GlacialCrevasseEvaluation{};
    const GlacialCrevasseEvaluation tributaryTwoCrevasses =
        tributaryTwoActive > 1.0e-4
            ? evaluateGlacialStreamCrevasseField(tributaryTwoSigned, tributaryTwoSignedMeters, tributaryTwoAlongMeters,
                                                 horizontalFilterWidthMeters, warpMediumTwo, warpFineOne,
                                                 0.5 * (crevasseZoneNoise + warpMediumOne), seracBreakNoise)
            : GlacialCrevasseEvaluation{};

    const double moraineClearance =
        1.0 - evaluateHermiteSmoothStep(0.14, 0.52, std::max(rawMedialWeight, lateralOpticalProfile));
    double combinedCrevasseDepth = evaluatePolynomialSmoothMaximum(
        trunkCrevasses.depthMeters, tributaryOneCrevasses.depthMeters * tributaryOneActive, 1.0);
    combinedCrevasseDepth = evaluatePolynomialSmoothMaximum(
                                combinedCrevasseDepth, tributaryTwoCrevasses.depthMeters * tributaryTwoActive, 1.0) *
                            moraineClearance;
    const double combinedCrevasseRim =
        std::max({trunkCrevasses.rimWeight, tributaryOneCrevasses.rimWeight * tributaryOneActive,
                  tributaryTwoCrevasses.rimWeight * tributaryTwoActive}) *
        moraineClearance;
    const double combinedOgiveBlue =
        std::max({trunkCrevasses.ogiveBlueIceFraction, tributaryOneCrevasses.ogiveBlueIceFraction * tributaryOneActive,
                  tributaryTwoCrevasses.ogiveBlueIceFraction * tributaryTwoActive}) *
        moraineClearance;
    const double combinedOgiveWave =
        (trunkCrevasses.ogiveWaveMeters + 0.50 * tributaryOneCrevasses.ogiveWaveMeters * tributaryOneActive +
         0.50 * tributaryTwoCrevasses.ogiveWaveMeters * tributaryTwoActive) *
        moraineClearance;
    const double confluenceWeight =
        evaluateHermiteSmoothStep(0.55, 1.05, trunkWallCoordinate) *
        (1.0 - evaluateHermiteSmoothStep(1.10, 1.55, std::min(tributaryOneWall, tributaryTwoWall)));

    return GlacialTroughFaceSample{
        .combinedWallCoordinate = combinedWall,
        .trunkWallCoordinate = trunkWallCoordinate,
        .medialMoraineWeight = std::clamp(rawMedialWeight, 0.0, 1.0),
        .medialMoraineHeightMeters = rawMedialHeightMeters,
        .lateralMoraineWeight = std::clamp(lateralOpticalProfile, 0.0, 1.0),
        .lateralMoraineHeightMeters = lateralHeightMeters,
        .crevasseDepthMeters = combinedCrevasseDepth,
        .crevasseDepthFraction = std::clamp(combinedCrevasseDepth / 5.4, 0.0, 1.0),
        .crevasseRimWeight = std::clamp(combinedCrevasseRim, 0.0, 1.0),
        .ogiveBlueIceFraction = std::clamp(combinedOgiveBlue, 0.0, 1.0),
        .ogiveWaveMeters = combinedOgiveWave,
        .confluenceWeight = std::clamp(confluenceWeight, 0.0, 1.0),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
