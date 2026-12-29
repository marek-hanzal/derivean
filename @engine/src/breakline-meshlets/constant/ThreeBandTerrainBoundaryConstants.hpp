#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::engine::threeBandTerrain {

// Single canonical owner of the three-band terrain transition distances in meters:
// Band A (0..1,024 m) -> Band B (1,024..60,000 m) -> Band C (60,000..224,000+ m adaptive to true horizon).
// Verified by static_assert against surfaceVolumetricTerrain::volumetricTerrainCutoffRadiusMeters in render and tests.
inline constexpr double canonicalBandAMaximumDistanceMeters = 1'024.0;
inline constexpr double canonicalBandBNearTransitionEndMeters = 1'536.0;
inline constexpr double canonicalBandBFarTransitionStartMeters = 54'000.0;
inline constexpr double canonicalBandBMaximumDistanceMeters = 60'000.0;
inline constexpr double canonicalBandCInnerHalfExtentMeters = canonicalBandBMaximumDistanceMeters;
inline constexpr double canonicalBandCOuterHalfExtentMeters = 224'000.0;
inline constexpr double canonicalBandCMaximumAdaptiveOuterHalfExtentMeters = 2'097'152.0;

// Band ownership hysteresis multipliers (+/-20%) preventing tile thrashing across band boundaries.
inline constexpr double canonicalBandHysteresisPromoteScale = 0.80;
inline constexpr double canonicalBandHysteresisDemoteScale = 1.20;

// Computes an adaptive Band C outer half-extent covering the true spherical horizon from any observer altitude
// (plus mountain-peak margin) so no sky void opens past 224..262 km when flying high.
[[nodiscard]] inline double computeAdaptiveBandCOuterHalfExtentMeters(double planetRadiusMeters,
                                                                      double observerAltitudeMeters) noexcept {
    const double safeRadiusMeters =
        (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 1'000.0) ? planetRadiusMeters : 6'371'000.0;
    const double safeAltitudeMeters =
        (std::isfinite(observerAltitudeMeters) && observerAltitudeMeters > 0.0) ? observerAltitudeMeters : 0.0;
    constexpr double peakHorizonMarginMeters = 16'000.0;
    const double effectiveAltitudeMeters = safeAltitudeMeters + peakHorizonMarginMeters;
    const double trueHorizonChartMeters =
        std::sqrt(2.0 * safeRadiusMeters * effectiveAltitudeMeters + effectiveAltitudeMeters * effectiveAltitudeMeters);
    const double paddedHorizonMeters = 1.25 * trueHorizonChartMeters;
    constexpr double quantizationStepMeters = 65'536.0;
    const double quantizedMeters = std::ceil(paddedHorizonMeters / quantizationStepMeters) * quantizationStepMeters;
    const double maximumRadiusLimitedMeters =
        std::min(canonicalBandCMaximumAdaptiveOuterHalfExtentMeters, 0.90 * safeRadiusMeters);
    const double upperBoundMeters = std::max(canonicalBandCOuterHalfExtentMeters, maximumRadiusLimitedMeters);
    return std::clamp(quantizedMeters, canonicalBandCOuterHalfExtentMeters, upperBoundMeters);
}

} // namespace derivean::engine::threeBandTerrain
