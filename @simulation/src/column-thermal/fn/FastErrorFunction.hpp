// Unified consteval Chebyshev wrappers for column-thermal melt mobility and VFT magma-ocean viscosity prefactors.
// Replaces 26.6 KB of runtime-initialized static tables with shared < 1 KB consteval .rodata tables in
// thermodynamics/fn/ChebyshevElementaryFunctions.hpp (Clenshaw 1955; Mason & Handscomb 2003; docs/credits.md).
#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

namespace derivean::simulation::columnThermal::detail {

inline constexpr double fastErrorFunctionDomainLimit = 6.0;
inline constexpr double fastMobilityInverseWidth = 1.0 / meltMobilityTransitionWidth;
inline constexpr double fastMobilityUpperDomain =
    planetColumns::crustMeltPercolationThreshold + fastErrorFunctionDomainLimit * meltMobilityTransitionWidth;
inline constexpr double fastMobilityLowerDomain =
    planetColumns::crustMeltPercolationThreshold - fastErrorFunctionDomainLimit * meltMobilityTransitionWidth;
inline constexpr double fastMobilityAtZeroLiquidFraction =
    0.5 * (1.0 + thermodynamics::compileTimeErrorFunction(-planetColumns::crustMeltPercolationThreshold *
                                                          fastMobilityInverseWidth));

// Evaluates 0.5 * (1 + erf((liquidFraction - 0.40) / 0.08)) using the shared 728-byte consteval piecewise Chebyshev
// error function (< 1e-15 across the entire real line, zero runtime static initialization).
[[nodiscard]] inline double evaluateFastColumnSmoothMeltMobility(double liquidFraction) noexcept {
    if (liquidFraction == 0.0) {
        return fastMobilityAtZeroLiquidFraction;
    }
    if (liquidFraction >= fastMobilityUpperDomain) {
        return 1.0;
    }
    if (liquidFraction <= fastMobilityLowerDomain) {
        return 0.0;
    }
    const double scaledCoordinate =
        (liquidFraction - planetColumns::crustMeltPercolationThreshold) * fastMobilityInverseWidth;
    return 0.5 * (1.0 + thermodynamics::evaluateChebyshevErrorFunction(scaledCoordinate));
}

// Evaluates exp(exponent) to < 2 ULP via the shared 88-byte consteval Chebyshev exponential (exact std::exp fallback
// outside [-700, 700]). Used for VFT liquid silicate magma-ocean viscosity prefactors.
[[nodiscard]] inline double evaluateFastNegativeExponential(double exponent) noexcept {
    return thermodynamics::evaluateChebyshevExponential(exponent);
}

} // namespace derivean::simulation::columnThermal::detail
