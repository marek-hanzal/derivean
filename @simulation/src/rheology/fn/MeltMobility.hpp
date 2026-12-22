#pragma once

#include "rheology/constant/RheologyConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::rheology {

// For |z| >= 6.0, erfc(6.0) = 2.15e-17 < 0.5 * ulp(1.0), so std::erf(z) == +-1.0 bit-exactly in IEEE-754 double.
[[nodiscard]] inline double exactErrorFunctionFastPath(double argument) noexcept {
    if (argument <= -6.0) {
        return -1.0;
    }
    return (argument >= 6.0) ? 1.0 : std::erf(argument);
}

// Canonical C-infinity Costa, Caricchi & Bagdassarov (2009) error-function melt mobility across percolation threshold.
[[nodiscard]] inline double smoothMeltMobilityFactor(
    double liquidFraction, double percolationThreshold = defaultMeltPercolationThreshold,
    double transitionWidth = defaultRheologicalTransitionWidth) noexcept {
    if (!(transitionWidth > 0.0)) {
        return (liquidFraction >= percolationThreshold) ? 1.0 : 0.0;
    }
    if (liquidFraction == 0.0 && percolationThreshold == defaultMeltPercolationThreshold &&
        transitionWidth == defaultRheologicalTransitionWidth) {
        static const double defaultMobilityAtZero =
            0.5 *
            (1.0 + exactErrorFunctionFastPath(-defaultMeltPercolationThreshold / defaultRheologicalTransitionWidth));
        return defaultMobilityAtZero;
    }
    return 0.5 * (1.0 + exactErrorFunctionFastPath((liquidFraction - percolationThreshold) / transitionWidth));
}

// Endpoint-normalized Costa et al. (2009) melt mobility mapping [0, 1] -> [0, 1] with exact 0 and 1 endpoints.
[[nodiscard]] inline double evaluateNormalizedMeltMobilityFactor(
    double liquidFraction, double percolationThreshold = defaultMeltPercolationThreshold,
    double transitionWidth = defaultRheologicalTransitionWidth) noexcept {
    const double clampedFraction = std::clamp(liquidFraction, 0.0, 1.0);
    if (clampedFraction <= 0.0 || clampedFraction >= 1.0) {
        return clampedFraction;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    if (!(transitionWidth > 0.0)) {
        return (clampedFraction >= clampedThreshold) ? 1.0 : 0.0;
    }
    const double inverseWidth = 1.0 / transitionWidth;
    const double lowerBound = exactErrorFunctionFastPath(-clampedThreshold * inverseWidth);
    const double span = exactErrorFunctionFastPath((1.0 - clampedThreshold) * inverseWidth) - lowerBound;
    if (!(span > 0.0)) {
        return clampedFraction;
    }
    const double evaluated = exactErrorFunctionFastPath((clampedFraction - clampedThreshold) * inverseWidth);
    return std::clamp((evaluated - lowerBound) / span, 0.0, 1.0);
}

// Exact analytic derivative d(evaluateNormalizedMeltMobilityFactor)/d(liquidFraction) >= 0 on (0, 1).
[[nodiscard]] inline double evaluateNormalizedMeltMobilityDerivative(
    double liquidFraction, double percolationThreshold = defaultMeltPercolationThreshold,
    double transitionWidth = defaultRheologicalTransitionWidth) noexcept {
    if (!(liquidFraction > 0.0) || !(liquidFraction < 1.0) || !(transitionWidth > 0.0)) {
        return 0.0;
    }
    const double clampedThreshold = std::clamp(percolationThreshold, 0.0, 1.0);
    const double inverseWidth = 1.0 / transitionWidth;
    const double span = exactErrorFunctionFastPath((1.0 - clampedThreshold) * inverseWidth) -
                        exactErrorFunctionFastPath(-clampedThreshold * inverseWidth);
    const double scaledOffset = (liquidFraction - clampedThreshold) * inverseWidth;
    return (span > 0.0)
               ? ((2.0 * std::numbers::inv_sqrtpi * inverseWidth * std::exp(-(scaledOffset * scaledOffset))) / span)
               : 1.0;
}

} // namespace derivean::simulation::rheology
