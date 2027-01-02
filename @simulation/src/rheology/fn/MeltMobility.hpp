#pragma once

#include "rheology/constant/RheologyConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

#include <algorithm>

namespace derivean::simulation::rheology {
namespace detail {

inline constexpr double defaultMobilityAtZero =
    0.5 * (1.0 + thermodynamics::compileTimeErrorFunction(-defaultMeltPercolationThreshold /
                                                          defaultRheologicalTransitionWidth));
inline constexpr double defaultNormalizedLowerError =
    thermodynamics::compileTimeErrorFunction(-defaultMeltPercolationThreshold / defaultRheologicalTransitionWidth);
inline constexpr double defaultNormalizedUpperError = thermodynamics::compileTimeErrorFunction(
    (1.0 - defaultMeltPercolationThreshold) / defaultRheologicalTransitionWidth);
inline constexpr double defaultNormalizedInverseSpan =
    1.0 / (defaultNormalizedUpperError - defaultNormalizedLowerError);

} // namespace detail

// Evaluates erf(z) via the shared 944-byte consteval piecewise Chebyshev table (< 1e-15 max error everywhere, exact
// +-1.0 for |z| >= 6.0 where erfc(6.0) = 2.15e-17 < 0.5 * ulp(1.0)).
[[nodiscard]] inline double exactErrorFunctionFastPath(double argument) noexcept {
    return thermodynamics::evaluateChebyshevErrorFunction(argument);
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
        return detail::defaultMobilityAtZero;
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
    if (clampedThreshold == defaultMeltPercolationThreshold && transitionWidth == defaultRheologicalTransitionWidth) {
        const double evaluated = exactErrorFunctionFastPath((clampedFraction - clampedThreshold) * inverseWidth);
        return std::clamp((evaluated - detail::defaultNormalizedLowerError) * detail::defaultNormalizedInverseSpan, 0.0,
                          1.0);
    }
    const double lowerBound = exactErrorFunctionFastPath(-clampedThreshold * inverseWidth);
    const double span = exactErrorFunctionFastPath((1.0 - clampedThreshold) * inverseWidth) - lowerBound;
    if (!(span > 0.0)) {
        return clampedFraction;
    }
    const double evaluated = exactErrorFunctionFastPath((clampedFraction - clampedThreshold) * inverseWidth);
    return std::clamp((evaluated - lowerBound) / span, 0.0, 1.0);
}

} // namespace derivean::simulation::rheology
