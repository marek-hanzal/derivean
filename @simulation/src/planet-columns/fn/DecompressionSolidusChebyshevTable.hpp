// 128-byte consteval Chebyshev warm-start for adiabatic peridotite decompression solidus crossing:
//   ln(u) - kappa * u = eta, where u = 1 + P / P_0 and kappa = alpha_m * P_0 / (e * rho_m * c_p,m).
// Gravity cancels identically from kappa, yielding a single 1D real-analytic curve (< 1.4e-6 warm-start error across
// 0..15 GPa -> 1 exact log1p Newton step reaches < 1e-12 without any std::expm1 call).
// See Clenshaw (1955) and Mason & Handscomb (2003) in docs/credits.md.
#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <cstddef>

namespace derivean::simulation::planetColumns::detail {

inline constexpr double canonicalSolidusAdiabatCoupling =
    (thermodynamics::forsteriteEquationOfState.thermalExpansionCoefficientPerKelvin *
     thermodynamics::forsteriteEquationOfState.solidus.pressureScalePascals) /
    (thermodynamics::forsteriteEquationOfState.solidus.exponent * referenceMantleDensityKilogramsPerCubicMeter *
     thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin);

// Domain covers u in [1.0, 6.5] (lithostatic pressures 0..15.125 GPa, > 4x the 3.5 GPa neutral-buoyancy ceiling).
inline constexpr double solidusCrossingLowerLogCoordinate = -canonicalSolidusAdiabatCoupling;
inline constexpr double solidusCrossingUpperPressureFactor = 6.5;
inline constexpr double solidusCrossingUpperLogCoordinate =
    thermodynamics::compileTimeNaturalLogarithm(solidusCrossingUpperPressureFactor) -
    canonicalSolidusAdiabatCoupling * solidusCrossingUpperPressureFactor;

[[nodiscard]] consteval double solveDimensionlessSolidusPressureFactor(double logCoordinate) noexcept {
    double lowerFactor = 1.0;
    double upperFactor = solidusCrossingUpperPressureFactor;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double midpoint = 0.5 * (lowerFactor + upperFactor);
        const double value =
            thermodynamics::compileTimeNaturalLogarithm(midpoint) - canonicalSolidusAdiabatCoupling * midpoint;
        if (value >= logCoordinate) {
            upperFactor = midpoint;
        } else {
            lowerFactor = midpoint;
        }
    }
    return 0.5 * (lowerFactor + upperFactor);
}

inline constexpr thermodynamics::ChebyshevPolynomial<15U> decompressionSolidusFactorChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<15U>(
        solidusCrossingLowerLogCoordinate, solidusCrossingUpperLogCoordinate,
        [](double logCoordinate) consteval noexcept {
            return solveDimensionlessSolidusPressureFactor(logCoordinate);
        });

inline constexpr std::size_t decompressionSolidusChebyshevTableBytes =
    sizeof(decompressionSolidusFactorChebyshev.coefficients);

static_assert(decompressionSolidusChebyshevTableBytes == 128U,
              "Decompression solidus Chebyshev table must be 128 bytes");

// Computes the 128-byte consteval Chebyshev warm-start pressure P_seed [Pa] for e * ln(1 + P(z)/P_0) - a * z = L,
// avoiding std::expm1 across 0..15 GPa while falling back cleanly to exact expm1 outside the canonical domain.
[[nodiscard]] inline double estimateDecompressionSolidusSeedPressurePascals(double logTemperatureRatio,
                                                                            double clampedFelsicMeters,
                                                                            double clampedBasaltMeters, double gravity,
                                                                            double adiabatExponentPerMeter) noexcept {
    const auto& solidus = thermodynamics::forsteriteEquationOfState.solidus;
    const double pressureScale = solidus.pressureScalePascals;
    const double exponent = solidus.exponent;
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double mantleGravity = mantleDensity * gravity;
    if (mantleGravity > 0.0) {
        const double coupling = (adiabatExponentPerMeter * pressureScale) / (exponent * mantleGravity);
        if (std::abs(coupling - canonicalSolidusAdiabatCoupling) <= 1.0e-9) {
            const double effectivePressureOffset =
                gravity * (clampedFelsicMeters * (referenceFelsicDensityKilogramsPerCubicMeter - mantleDensity) +
                           clampedBasaltMeters * (referenceBasaltDensityKilogramsPerCubicMeter - mantleDensity));
            const double logCoordinate =
                (logTemperatureRatio -
                 adiabatExponentPerMeter * (pressureScale + effectivePressureOffset) / mantleGravity) /
                exponent;
            if (logCoordinate >= solidusCrossingLowerLogCoordinate &&
                logCoordinate <= solidusCrossingUpperLogCoordinate) {
                const double pressureFactor =
                    thermodynamics::evaluateChebyshevPolynomial(decompressionSolidusFactorChebyshev, logCoordinate);
                return pressureScale * std::max(0.0, pressureFactor - 1.0);
            }
        }
    }
    return pressureScale * std::expm1(logTemperatureRatio / exponent);
}

[[nodiscard]] inline double invertLithostaticPressureToDepthMeters(double pressurePascals, double clampedFelsicMeters,
                                                                   double clampedBasaltMeters,
                                                                   double gravity) noexcept {
    if (!(pressurePascals > 0.0) || !(gravity > 0.0)) {
        return 0.0;
    }
    const double felsicGradient = referenceFelsicDensityKilogramsPerCubicMeter * gravity;
    const double felsicBasePressure = clampedFelsicMeters * felsicGradient;
    if (pressurePascals <= felsicBasePressure) {
        return pressurePascals / felsicGradient;
    }
    const double basaltGradient = referenceBasaltDensityKilogramsPerCubicMeter * gravity;
    const double crustBasePressure = felsicBasePressure + clampedBasaltMeters * basaltGradient;
    if (pressurePascals <= crustBasePressure) {
        return clampedFelsicMeters + (pressurePascals - felsicBasePressure) / basaltGradient;
    }
    return (clampedFelsicMeters + clampedBasaltMeters) +
           (pressurePascals - crustBasePressure) / (referenceMantleDensityKilogramsPerCubicMeter * gravity);
}

[[nodiscard]] inline bool areDepthsInSameLithostaticLayer(double firstDepthMeters, double secondDepthMeters,
                                                          double clampedFelsicMeters,
                                                          double totalCrustMeters) noexcept {
    if (firstDepthMeters >= totalCrustMeters && secondDepthMeters >= totalCrustMeters) {
        return true;
    }
    if (firstDepthMeters < clampedFelsicMeters && secondDepthMeters < clampedFelsicMeters) {
        return true;
    }
    return firstDepthMeters >= clampedFelsicMeters && firstDepthMeters < totalCrustMeters &&
           secondDepthMeters >= clampedFelsicMeters && secondDepthMeters < totalCrustMeters;
}

} // namespace derivean::simulation::planetColumns::detail
