// Compile-time Chebyshev tables for H2O boiling-point inversion T_boil(ln P) (256 B) and regularized Watson latent
// heat of vaporization (4-panel degree-11, 384 B). See Clenshaw (1955), Mason & Handscomb (2003), Wagner & Pruss
// (2002), and Murphy & Koop (2005) in docs/credits.md.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <cstddef>

namespace derivean::simulation::columnAtmosphere::detail {

inline constexpr double waterBoilingMinimumTemperatureKelvin = 110.0;
inline constexpr double waterCriticalLogPressure =
    thermodynamics::compileTimeNaturalLogarithm(waterCriticalPointPressurePascals);

[[nodiscard]] consteval double compileTimeWaterLiquidLogSaturationPressure(double temperatureKelvin) noexcept {
    const double criticalTemperature = waterCriticalPointTemperatureKelvin;
    const double reducedComplement =
        temperatureKelvin >= criticalTemperature ? 0.0 : (1.0 - temperatureKelvin / criticalTemperature);
    const double rootComplement = thermodynamics::compileTimeSquareRoot(reducedComplement);
    const double cubeComplement = reducedComplement * reducedComplement * reducedComplement;
    const double fourthComplement = cubeComplement * reducedComplement;
    const double polynomial = (-7.85951783 * reducedComplement) + (1.84408259 * reducedComplement * rootComplement) +
                              (-11.7866497 * cubeComplement) + (22.6807411 * cubeComplement * rootComplement) +
                              (-15.9618719 * fourthComplement) +
                              (1.80122502 * fourthComplement * cubeComplement * rootComplement);
    return waterCriticalLogPressure + (criticalTemperature / temperatureKelvin) * polynomial;
}

[[nodiscard]] consteval double compileTimeWaterIceLogSaturationPressure(double temperatureKelvin) noexcept {
    return 9.550426 - (5723.265 / temperatureKelvin) +
           (3.53068 * thermodynamics::compileTimeNaturalLogarithm(temperatureKelvin)) -
           (0.00728332 * temperatureKelvin);
}

inline constexpr double waterMinimumLogSaturationPressure =
    compileTimeWaterIceLogSaturationPressure(waterBoilingMinimumTemperatureKelvin);
inline constexpr double waterTriplePointIceLogSaturationPressure =
    compileTimeWaterIceLogSaturationPressure(waterTriplePointTemperatureKelvin);
inline constexpr double waterTriplePointLiquidLogSaturationPressure =
    compileTimeWaterLiquidLogSaturationPressure(waterTriplePointTemperatureKelvin);
inline constexpr double waterMinimumSaturationPressurePascals =
    thermodynamics::compileTimeExponential(waterMinimumLogSaturationPressure);
inline constexpr double waterTriplePointIceSaturationPressurePascals =
    thermodynamics::compileTimeExponential(waterTriplePointIceLogSaturationPressure);
inline constexpr double waterTriplePointLiquidSaturationPressurePascals =
    thermodynamics::compileTimeExponential(waterTriplePointLiquidLogSaturationPressure);

// Liquid branch uses s = sqrt(ln(P_c) - ln(P)) to remove the Wagner & Pruss tau^(3/2) critical-point singularity,
// improving Chebyshev warm-start accuracy near T_c by ~1000x (from 1.9e-2 K to < 2.4e-5 K).
inline constexpr double waterLiquidRootLogPressureSpan =
    thermodynamics::compileTimeSquareRoot(waterCriticalLogPressure - waterTriplePointLiquidLogSaturationPressure);

[[nodiscard]] consteval double invertWaterIceLogSaturationPressure(double targetLogPressure) noexcept {
    double lowerTemperature = waterBoilingMinimumTemperatureKelvin;
    double upperTemperature = waterTriplePointTemperatureKelvin;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double midpoint = 0.5 * (lowerTemperature + upperTemperature);
        if (compileTimeWaterIceLogSaturationPressure(midpoint) >= targetLogPressure) {
            upperTemperature = midpoint;
        } else {
            lowerTemperature = midpoint;
        }
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

[[nodiscard]] consteval double invertWaterLiquidLogSaturationPressure(double targetLogPressure) noexcept {
    double lowerTemperature = waterTriplePointTemperatureKelvin;
    double upperTemperature = waterCriticalPointTemperatureKelvin;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double midpoint = 0.5 * (lowerTemperature + upperTemperature);
        if (compileTimeWaterLiquidLogSaturationPressure(midpoint) >= targetLogPressure) {
            upperTemperature = midpoint;
        } else {
            lowerTemperature = midpoint;
        }
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

// 2-panel consteval Chebyshev Estrin boiling-point warm-start tables (256 bytes total).
inline constexpr thermodynamics::ChebyshevPolynomial<15U> waterIceBoilingChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<15U>(
        waterMinimumLogSaturationPressure, waterTriplePointIceLogSaturationPressure,
        [](double targetLogPressure) consteval noexcept {
            return invertWaterIceLogSaturationPressure(targetLogPressure);
        });

inline constexpr thermodynamics::ChebyshevPolynomial<15U> waterLiquidBoilingChebyshev =
    thermodynamics::buildChebyshevEstrinPolynomial<15U>(
        0.0, waterLiquidRootLogPressureSpan, [](double rootLogDeficit) consteval noexcept {
            return invertWaterLiquidLogSaturationPressure(waterCriticalLogPressure - rootLogDeficit * rootLogDeficit);
        });

// 4-panel consteval Chebyshev Estrin Watson latent-heat power law s^1.52 where s = (reducedDistance + 0.03)^0.25
// (384 bytes, 4 FMA latency levels, < 2e-15 absolute / < 1e-14 relative accuracy across T in [0, 647.096] K).
static_assert(waterWatsonRegularizationOffset == 0.03 && waterWatsonLatentHeatExponent == 0.38);
inline constexpr double watsonQuarterRootLowerBound =
    thermodynamics::compileTimeSquareRoot(thermodynamics::compileTimeSquareRoot(waterWatsonRegularizationOffset));
inline constexpr double watsonMaximumReducedDistance =
    waterCriticalPointTemperatureKelvin / (waterCriticalPointTemperatureKelvin - waterBoilingPointTemperatureKelvin);
inline constexpr double watsonQuarterRootUpperBound = thermodynamics::compileTimeSquareRoot(
    thermodynamics::compileTimeSquareRoot(watsonMaximumReducedDistance + waterWatsonRegularizationOffset));

inline constexpr thermodynamics::PiecewiseChebyshevTable<4U, 11U> watsonLatentHeatChebyshevTable =
    thermodynamics::buildPiecewiseChebyshevEstrinTable<4U, 11U>(
        watsonQuarterRootLowerBound, watsonQuarterRootUpperBound, [](double quarterRootArgument) consteval noexcept {
            return thermodynamics::compileTimePower(quarterRootArgument, 4.0 * waterWatsonLatentHeatExponent);
        });

inline constexpr std::size_t waterBoilingChebyshevTableBytes =
    sizeof(waterIceBoilingChebyshev.coefficients) + sizeof(waterLiquidBoilingChebyshev.coefficients);
inline constexpr std::size_t waterLatentHeatChebyshevTableBytes =
    sizeof(watsonLatentHeatChebyshevTable.panelCoefficients);

static_assert(waterBoilingChebyshevTableBytes == 256U, "Water boiling Chebyshev tables must be 256 bytes");
static_assert(waterLatentHeatChebyshevTableBytes == 384U, "Water latent-heat Chebyshev tables must be 384 bytes");

} // namespace derivean::simulation::columnAtmosphere::detail
