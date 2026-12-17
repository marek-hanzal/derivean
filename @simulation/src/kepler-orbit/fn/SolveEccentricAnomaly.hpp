#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::astronomy {

// Safeguarded Halley + bisection solver for Kepler's equation M = E - e * sin(E) (Danby 1988; JPL Approximate
// Positions of the Planets). Converges to < 1e-13 rad across all elliptic eccentricities e in [0, 0.999999]
// and never returns NaN for finite inputs.
[[nodiscard]] inline double solveEccentricAnomaly(double meanAnomalyRadians, double eccentricity) noexcept {
    constexpr double fullRevolutionRadians = 2.0 * std::numbers::pi;
    const double wrappedMeanAnomaly = std::remainder(meanAnomalyRadians, fullRevolutionRadians);
    const double safeEccentricity = std::clamp(eccentricity, 0.0, 0.999999);
    if (safeEccentricity == 0.0 || wrappedMeanAnomaly == 0.0) {
        return wrappedMeanAnomaly;
    }

    double eccentricAnomaly =
        safeEccentricity < 0.8
            ? (wrappedMeanAnomaly + safeEccentricity * std::sin(wrappedMeanAnomaly))
            : std::clamp(wrappedMeanAnomaly + std::copysign(0.85 * safeEccentricity, wrappedMeanAnomaly),
                         -std::numbers::pi, std::numbers::pi);
    constexpr double residualTolerance = 4.0 * std::numeric_limits<double>::epsilon();
    for (int iteration = 0; iteration < 16; ++iteration) {
        const double sineAnomaly = std::sin(eccentricAnomaly);
        const double cosineAnomaly = std::cos(eccentricAnomaly);
        const double residual = eccentricAnomaly - safeEccentricity * sineAnomaly - wrappedMeanAnomaly;
        if (std::abs(residual) <= residualTolerance) {
            return eccentricAnomaly;
        }
        const double firstDerivative = 1.0 - safeEccentricity * cosineAnomaly;
        const double secondDerivative = safeEccentricity * sineAnomaly;
        const double halleyDenominator = firstDerivative - 0.5 * residual * secondDerivative / firstDerivative;
        const double step =
            std::abs(halleyDenominator) > 1.0e-12 ? (residual / halleyDenominator) : (residual / firstDerivative);
        eccentricAnomaly = std::clamp(eccentricAnomaly - step, -std::numbers::pi, std::numbers::pi);
    }

    double lowerBound = -std::numbers::pi;
    double upperBound = std::numbers::pi;
    for (int bisectionIndex = 0; bisectionIndex < 64; ++bisectionIndex) {
        const double midpoint = 0.5 * (lowerBound + upperBound);
        const double residual = midpoint - safeEccentricity * std::sin(midpoint) - wrappedMeanAnomaly;
        if (residual < 0.0) {
            lowerBound = midpoint;
        } else {
            upperBound = midpoint;
        }
    }
    return 0.5 * (lowerBound + upperBound);
}

} // namespace derivean::simulation::astronomy
