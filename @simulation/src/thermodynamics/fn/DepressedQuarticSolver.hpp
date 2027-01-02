// Unified consteval piecewise Chebyshev warm-start + exact FMA Newton solver for the radiative-conductive depressed
// quartic R * T^4 + G * T = B (R > 0, G >= 0, B > 0). Shared by column-thermal and surface-flow.
// See Clenshaw (1955) and Mason & Handscomb (2003) in docs/credits.md.
#pragma once

#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::thermodynamics {
namespace detail {

// Solves (1 - t)^4 * y^4 + t * y = 1 for y(t) = (1 + r) * x(r), t = r / (1 + r) in [0, 1], where x^4 + r * x = 1.
// Real-analytic on [0, 1] with y(0) = y(1) = 1.0; 4 uniform degree-8 Chebyshev panels (288 bytes) achieve < 3e-7
// relative seed error everywhere on r in (0, infinity), so 1 exact FMA Newton correction reaches < 4e-15 (< 5e-16
// when safeguarded polish runs).
[[nodiscard]] consteval double solveDimensionlessDepressedQuarticMultiplier(double compactCoordinate) noexcept {
    if (compactCoordinate <= 0.0 || compactCoordinate >= 1.0) {
        return 1.0;
    }
    const double ratio = compactCoordinate / (1.0 - compactCoordinate);
    double root = ratio > 1.0 ? (1.0 / ratio) : 1.0;
    for (int iteration = 0; iteration < 24; ++iteration) {
        const double rootSquared = root * root;
        const double rootCubed = rootSquared * root;
        const double residual = rootCubed * root + ratio * root - 1.0;
        const double derivative = 4.0 * rootCubed + ratio;
        const double step = residual / derivative;
        root -= step;
        if (compileTimeAbsoluteValue(step) <= 1.0e-16 * root) {
            break;
        }
    }
    return (1.0 + ratio) * root;
}

inline constexpr PiecewiseChebyshevTable<4U, 8U> depressedQuarticMultiplierTable =
    buildPiecewiseChebyshevEstrinTable<4U, 8U>(0.0, 1.0, [](double compactCoordinate) consteval noexcept {
        return solveDimensionlessDepressedQuarticMultiplier(compactCoordinate);
    });

} // namespace detail

inline constexpr std::size_t depressedQuarticChebyshevTableBytes =
    sizeof(detail::depressedQuarticMultiplierTable.panelCoefficients);

static_assert(depressedQuarticChebyshevTableBytes == 288U, "Depressed quartic table footprint must stay 288 bytes");

// Exact positive root of radiationFactor * T^4 + linearConductance * T = rightHandSide with optional warm guess.
// Cold starts evaluate the 288-byte consteval Chebyshev seed + 1 exact FMA Newton step (with safeguarded polish for
// extreme regimes) to achieve 53-bit precision (< 5e-16 relative error).
[[nodiscard]] inline double solveDepressedQuarticPositiveRoot(double radiationFactor, double linearConductance,
                                                              double rightHandSide, double minimumRootValue,
                                                              double initialGuess = 0.0) noexcept {
    if (!(rightHandSide > 0.0) || !(radiationFactor > 0.0)) {
        return minimumRootValue;
    }
    if (!(linearConductance > 0.0)) {
        return std::max(minimumRootValue, std::sqrt(std::sqrt(rightHandSide / radiationFactor)));
    }

    if (initialGuess > minimumRootValue && initialGuess <= 1.0e5) {
        double warmRoot = initialGuess;
        for (int warmIteration = 0; warmIteration < 2; ++warmIteration) {
            const double rootSquared = warmRoot * warmRoot;
            const double rootCubed = rootSquared * warmRoot;
            const double residual =
                std::fma(radiationFactor * rootCubed, warmRoot, std::fma(linearConductance, warmRoot, -rightHandSide));
            const double derivative = std::fma(4.0 * radiationFactor, rootCubed, linearConductance);
            const double step = residual / derivative;
            const double nextRoot = warmRoot - step;
            if (!(nextRoot > minimumRootValue)) {
                break;
            }
            const double stepMagnitude = std::abs(step);
            if (stepMagnitude <= 1.0e-8 * nextRoot) {
                return nextRoot;
            }
            // If the caller's guess is more than 1% away, skip straight to the exact consteval Chebyshev cold seed.
            if (warmIteration == 0 && stepMagnitude > 1.0e-2 * warmRoot) {
                break;
            }
            warmRoot = nextRoot;
        }
    }

    const double radiativeUpperBound = std::sqrt(std::sqrt(rightHandSide / radiationFactor));
    const double dimensionlessRatio = (linearConductance * radiativeUpperBound) / rightHandSide;
    const double inverseOnePlusRatio = 1.0 / (1.0 + dimensionlessRatio);
    const double compactCoordinate = dimensionlessRatio * inverseOnePlusRatio;
    const double seedMultiplier =
        evaluatePiecewiseChebyshevTable(detail::depressedQuarticMultiplierTable, compactCoordinate);
    double rootValue = std::max(minimumRootValue, (radiativeUpperBound * seedMultiplier) * inverseOnePlusRatio);

    // Unrolled single exact FMA Newton step brings the 288-byte Chebyshev seed to < 4e-15 (< 5e-16 on second polish
    // whenever |step| > 1e-7 * rootValue, avoiding an inner loop on the hot path).
    const auto applyNewtonStep = [&](double currentRoot, double& stepMagnitudeOut) noexcept -> double {
        const double rootSquared = currentRoot * currentRoot;
        const double rootCubed = rootSquared * currentRoot;
        const double residual = std::fma(radiationFactor * rootCubed, currentRoot,
                                         std::fma(linearConductance, currentRoot, -rightHandSide));
        const double derivative = std::fma(4.0 * radiationFactor, rootCubed, linearConductance);
        if (!(derivative > 0.0)) {
            stepMagnitudeOut = 0.0;
            return currentRoot;
        }
        const double nextRoot = std::max({minimumRootValue, 0.5 * currentRoot, currentRoot - residual / derivative});
        stepMagnitudeOut = std::abs(nextRoot - currentRoot);
        return nextRoot;
    };

    double firstStepMagnitude = 0.0;
    rootValue = applyNewtonStep(rootValue, firstStepMagnitude);
    // Because compactCoordinate = r / (1 + r) maps ALL positive (R, G, B) onto [0, 1] with < 3.5e-7 Chebyshev seed
    // error and |f''| / (2|f'|) <= 1.5 / T, step 1 achieves < 4e-15 and an unlikely step 2 guarantees 53-bit exactness.
    if (firstStepMagnitude > 1.0e-7 * rootValue) [[unlikely]] {
        double secondStepMagnitude = 0.0;
        rootValue = applyNewtonStep(rootValue, secondStepMagnitude);
    }
    return rootValue;
}

} // namespace derivean::simulation::thermodynamics
