#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct GlacialCrevasseEvaluation {
    double depthMeters = 0.0;
    double depthFraction = 0.0;
    double rimWeight = 0.0;
    double ogiveBlueIceFraction = 0.0;
    double ogiveWaveMeters = 0.0;
};

[[nodiscard]] inline double evaluateMoraineRidgeProfile(double signedDistanceMeters, double halfWidthMeters) noexcept {
    const double normalizedDistance = std::abs(signedDistanceMeters) / std::max(halfWidthMeters, 1.0);
    constexpr double crestRounding = 0.10;
    const double smoothDistance =
        std::sqrt(normalizedDistance * normalizedDistance + crestRounding * crestRounding) - crestRounding;
    return std::pow(std::clamp(1.0 - smoothDistance, 0.0, 1.0), 1.35);
}

[[nodiscard]] inline double evaluateSmoothCrevasseTrench(double unboundedPhase, double halfWidthPhase,
                                                         double& rimWeightOut) noexcept {
    const double wrappedDistance = std::abs(wrapUnitIntervalPhase(unboundedPhase) - 0.5);
    constexpr double bottomRounding = 0.024;
    const double smoothedDistance =
        std::sqrt(wrappedDistance * wrappedDistance + bottomRounding * bottomRounding) - bottomRounding;
    const double trench = std::pow(1.0 - evaluateHermiteSmoothStep(0.0, halfWidthPhase, smoothedDistance), 1.18);
    const double outerRim =
        1.0 - evaluateHermiteSmoothStep(halfWidthPhase * 0.48, halfWidthPhase * 1.75, smoothedDistance);
    rimWeightOut = std::clamp(outerRim * (1.0 - 0.40 * trench), 0.0, 1.0);
    return trench;
}

// Arcuate convex-up-valley transverse crevasses with organic lens-pinched serac bridges, oblique chevron shear-margin
// crevasses, macro icefall fractures, and Band-B-coherent Forbes blue-ice ogives (all Nyquist-gated cleanly).
[[nodiscard]] inline GlacialCrevasseEvaluation evaluateGlacialStreamCrevasseField(
    double signedCrossCoordinate, double signedCrossMeters, double alongFlowMeters, double horizontalFilterWidthMeters,
    double warpMedium, double warpFine, double crevasseZoneNoise, double seracBreakNoise) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double absoluteCross = std::abs(signedCrossCoordinate);
    const double tongueMask = 1.0 - evaluateHermiteSmoothStep(0.66, 0.77, absoluteCross);
    if (!(tongueMask > 1.0e-4)) {
        return {};
    }

    const double nyquistPrimary = evaluateWavelengthNyquistWeight(42.0, horizontalFilterWidthMeters);
    const double nyquistChevron = evaluateWavelengthNyquistWeight(36.0, horizontalFilterWidthMeters);
    const double nyquistMacro = evaluateWavelengthNyquistWeight(94.0, horizontalFilterWidthMeters);
    const double nyquistOgive = evaluateWavelengthNyquistWeight(210.0, horizontalFilterWidthMeters);

    const double tensileZoneIntensity = 0.52 + 0.48 * evaluateHermiteSmoothStep(-0.30, 0.48, crevasseZoneNoise);
    const double icefallZoneIntensity = evaluateHermiteSmoothStep(-0.12, 0.52, crevasseZoneNoise);
    const double organicLensWeight = 0.36 + 0.64 * evaluateHermiteSmoothStep(-0.42, 0.45, seracBreakNoise);
    const double phaseJitter = 0.24 * seracBreakNoise + 0.32 * warpFine;

    double primaryDepthMeters = 0.0;
    double primaryRim = 0.0;
    if (nyquistPrimary > 1.0e-4) {
        const double arcuatePhase =
            alongFlowMeters / 44.0 + 1.68 * (signedCrossCoordinate * signedCrossCoordinate) + phaseJitter;
        const double primaryTrench = evaluateSmoothCrevasseTrench(arcuatePhase, 0.165, primaryRim);
        primaryDepthMeters = 7.4 * tensileZoneIntensity * organicLensWeight * nyquistPrimary * primaryTrench;
        primaryRim *= nyquistPrimary * tensileZoneIntensity * (0.45 + 0.55 * organicLensWeight);
    }

    double chevronDepthMeters = 0.0;
    double chevronRim = 0.0;
    const double shearMarginGate = evaluateHermiteSmoothStep(0.36, 0.54, absoluteCross) *
                                   (1.0 - evaluateHermiteSmoothStep(0.68, 0.77, absoluteCross));
    if (nyquistChevron > 1.0e-4 && shearMarginGate > 1.0e-4) {
        const double chevronPhase =
            (alongFlowMeters + 0.92 * std::abs(signedCrossMeters)) / 38.0 + 0.28 * warpFine - 0.18 * seracBreakNoise;
        const double chevronTrench = evaluateSmoothCrevasseTrench(chevronPhase, 0.158, chevronRim);
        chevronDepthMeters = 5.6 * shearMarginGate * organicLensWeight * nyquistChevron * chevronTrench;
        chevronRim *= shearMarginGate * nyquistChevron;
    }

    double macroDepthMeters = 0.0;
    double macroRim = 0.0;
    if (nyquistMacro > 1.0e-4) {
        const double macroArcPhase =
            alongFlowMeters / 94.0 + 1.55 * (signedCrossCoordinate * signedCrossCoordinate) + 0.30 * warpMedium;
        const double macroTrench = evaluateSmoothCrevasseTrench(macroArcPhase, 0.145, macroRim);
        macroDepthMeters = 4.6 * (0.38 + 0.62 * icefallZoneIntensity) * nyquistMacro * macroTrench;
        macroRim *= nyquistMacro * (0.42 + 0.58 * icefallZoneIntensity);
    }

    const double combinedDepthMeters =
        std::min(9.0, evaluatePolynomialSmoothMaximum(primaryDepthMeters, chevronDepthMeters, 1.4) +
                          0.50 * macroDepthMeters) *
        tongueMask;
    const double combinedRim = std::clamp(std::max({primaryRim, chevronRim, 0.85 * macroRim}) * tongueMask, 0.0, 1.0);

    // Curved Forbes ablation ogive swells & aerial-visible blue-ice crevasse arcs (210 m wavelength).
    const double ogivePhaseRadians =
        twoPi * (alongFlowMeters / 210.0 + 0.72 * (signedCrossCoordinate * signedCrossCoordinate) + 0.18 * warpMedium);
    const double ogiveSine = std::sin(ogivePhaseRadians);
    const double ogiveWaveMeters = 3.2 * ogiveSine * nyquistOgive * tongueMask;
    const double ogiveBlueIceFraction = std::clamp(evaluateHermiteSmoothStep(-0.18, 0.74, -ogiveSine) *
                                                       (0.50 + 0.50 * icefallZoneIntensity) * nyquistOgive * tongueMask,
                                                   0.0, 1.0);

    return GlacialCrevasseEvaluation{
        .depthMeters = combinedDepthMeters,
        .depthFraction = std::clamp(combinedDepthMeters / 5.4, 0.0, 1.0),
        .rimWeight = combinedRim,
        .ogiveBlueIceFraction = ogiveBlueIceFraction,
        .ogiveWaveMeters = ogiveWaveMeters,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
