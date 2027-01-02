// Safeguarded Dowell & Jarratt (1971) Illinois modified regula-falsi root solver with guaranteed bisection fallback
// for strictly increasing continuous 1D equations (f(lower) < 0 < f(upper)). See docs/credits.md.
#pragma once

#include <cmath>

namespace derivean::simulation::thermodynamics {

template <typename ResidualEvaluator>
[[nodiscard]] inline double solveMonotonicBracketedIllinoisRoot(
    double lowerCoordinate, double lowerResidual, double upperCoordinate, double upperResidual,
    double coordinateTolerance, double residualTolerance, int maximumIterations,
    ResidualEvaluator&& evaluateResidual) noexcept(noexcept(evaluateResidual(lowerCoordinate))) {
    double weightedLowerResidual = lowerResidual;
    double weightedUpperResidual = upperResidual;
    int consecutiveSameSideCount = 0;
    int lastUpdatedSide = 0;
    for (int iteration = 0; iteration < maximumIterations; ++iteration) {
        const double span = upperCoordinate - lowerCoordinate;
        if (span <= coordinateTolerance) {
            break;
        }
        double candidate = 0.5 * (lowerCoordinate + upperCoordinate);
        const double denominator = weightedUpperResidual - weightedLowerResidual;
        if (consecutiveSameSideCount < 3 && denominator > 0.0) {
            const double secantCandidate =
                (lowerCoordinate * weightedUpperResidual - upperCoordinate * weightedLowerResidual) / denominator;
            const double interiorMargin = 1.0e-9 * span;
            if (secantCandidate > lowerCoordinate + interiorMargin &&
                secantCandidate < upperCoordinate - interiorMargin) {
                candidate = secantCandidate;
            }
        }
        const double candidateResidual = evaluateResidual(candidate);
        if (std::abs(candidateResidual) <= residualTolerance) {
            return candidate;
        }
        if (candidateResidual > 0.0) {
            upperCoordinate = candidate;
            weightedUpperResidual = candidateResidual;
            if (lastUpdatedSide == 1) {
                weightedLowerResidual *= 0.5;
                ++consecutiveSameSideCount;
            } else {
                lastUpdatedSide = 1;
                consecutiveSameSideCount = 1;
            }
        } else {
            lowerCoordinate = candidate;
            weightedLowerResidual = candidateResidual;
            if (lastUpdatedSide == -1) {
                weightedUpperResidual *= 0.5;
                ++consecutiveSameSideCount;
            } else {
                lastUpdatedSide = -1;
                consecutiveSameSideCount = 1;
            }
        }
    }
    return 0.5 * (lowerCoordinate + upperCoordinate);
}

} // namespace derivean::simulation::thermodynamics
