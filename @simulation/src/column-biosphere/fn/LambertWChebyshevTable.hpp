// 336-byte consteval 3-panel Chebyshev warm-start for principal Lambert W_0(x) on (0, e^16], paired with Corless et
// al. (1996) asymptotic seed for x > e^16 (< 9e-9 relative error everywhere -> 1 exact Halley step achieves full
// 53-bit precision across (0, infinity)). See Clenshaw (1955), Mason & Handscomb (2003), and Corless et al. (1996) in
// docs/credits.md.
#pragma once

#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <cstddef>

namespace derivean::simulation::columnBiosphere::detail {

[[nodiscard]] consteval double compileTimePrincipalLambertW(double argument) noexcept {
    if (!(argument > 0.0)) {
        return 0.0;
    }
    double estimate = argument < 1.0 ? argument : thermodynamics::compileTimeNaturalLogarithm(1.0 + argument);
    for (int iteration = 0; iteration < 20; ++iteration) {
        const double exponential = thermodynamics::compileTimeExponential(estimate);
        const double residual = estimate * exponential - argument;
        const double denominator =
            exponential * (estimate + 1.0) - ((estimate + 2.0) * residual) / (2.0 * estimate + 2.0);
        const double step = residual / denominator;
        estimate -= step;
        if (estimate < 0.0) {
            estimate = 0.0;
        }
        if (thermodynamics::compileTimeAbsoluteValue(step) <= 1.0e-16 * (1.0 + estimate)) {
            break;
        }
    }
    return estimate;
}

// Panel 0: W_0(x) / x on x in [0, 1] preserves full relative accuracy all the way down to subnormal x -> 0+.
inline constexpr thermodynamics::ChebyshevPolynomial<13U> lambertUnitRatioChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<13U>(0.0, 1.0, [](double argument) consteval noexcept {
        return argument <= 0.0 ? 1.0 : (compileTimePrincipalLambertW(argument) / argument);
    });

// Panel 1: W_0(exp(L)) on L in [0, 4] (x in [1, e^4]).
inline constexpr double lambertMediumUpperLogArgument = 4.0;
inline constexpr double lambertLargeUpperLogArgument = 16.0;

inline constexpr thermodynamics::ChebyshevPolynomial<13U> lambertMediumLogChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<13U>(
        0.0, lambertMediumUpperLogArgument, [](double logArgument) consteval noexcept {
            return compileTimePrincipalLambertW(thermodynamics::compileTimeExponential(logArgument));
        });

// Panel 2: W_0(exp(L)) on L in [4, 16] (x in [e^4, e^16]).
inline constexpr thermodynamics::ChebyshevPolynomial<13U> lambertLargeLogChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<13U>(
        lambertMediumUpperLogArgument, lambertLargeUpperLogArgument, [](double logArgument) consteval noexcept {
            return compileTimePrincipalLambertW(thermodynamics::compileTimeExponential(logArgument));
        });

inline constexpr std::size_t lambertWChebyshevTableBytes = sizeof(lambertUnitRatioChebyshev.coefficients) +
                                                           sizeof(lambertMediumLogChebyshev.coefficients) +
                                                           sizeof(lambertLargeLogChebyshev.coefficients);

static_assert(lambertWChebyshevTableBytes == 336U, "Lambert W0 Chebyshev tables must be 336 bytes");

} // namespace derivean::simulation::columnBiosphere::detail
