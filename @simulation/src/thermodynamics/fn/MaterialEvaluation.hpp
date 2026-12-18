#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/PhaseProperties.hpp"
#include "thermodynamics/schema/TemperatureRange.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <algorithm>
#include <cmath>
#include <expected>
#include <utility>

namespace derivean::simulation::thermodynamics {
[[nodiscard]] bool isValidMaterialEquationOfState(const MaterialEquationOfState& equation);

[[nodiscard]] inline double evaluateSimonGlatzelCurveKelvin(const SimonGlatzelCurve& curve,
                                                            double pressurePascals) noexcept {
    if (curve.pressureScalePascals > 0.0 && curve.exponent > 0.0 && pressurePascals > 0.0) {
        return curve.referenceTemperatureKelvin *
               std::exp(curve.exponent * std::log1p(pressurePascals / curve.pressureScalePascals));
    }
    return curve.referenceTemperatureKelvin;
}

[[nodiscard]] inline std::pair<double, double> solidusAndLiquidusTemperaturesKelvin(
    const MaterialEquationOfState& equation, double pressurePascals) noexcept {
    const double solidusKelvin = evaluateSimonGlatzelCurveKelvin(equation.solidus, pressurePascals);
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    if (equation.liquidus) {
        return {solidusKelvin,
                std::max(evaluateSimonGlatzelCurveKelvin(*equation.liquidus, pressurePascals), minimumLiquidusKelvin)};
    }
    return {solidusKelvin, minimumLiquidusKelvin};
}

[[nodiscard]] inline double solidusTemperatureKelvin(const MaterialEquationOfState& equation,
                                                     double pressurePascals) noexcept {
    return evaluateSimonGlatzelCurveKelvin(equation.solidus, pressurePascals);
}

[[nodiscard]] inline double liquidusTemperatureKelvin(const MaterialEquationOfState& equation,
                                                      double pressurePascals) noexcept {
    return solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals).second;
}

[[nodiscard]] inline double liquidMassFraction(double temperatureKelvin, double solidusKelvin,
                                               double liquidusKelvin) noexcept {
    if (temperatureKelvin <= solidusKelvin) {
        return 0.0;
    }
    if (temperatureKelvin >= liquidusKelvin) {
        return 1.0;
    }
    return (temperatureKelvin - solidusKelvin) / (liquidusKelvin - solidusKelvin);
}

[[nodiscard]] inline double specificInternalEnergyJoulesPerKilogram(const MaterialEquationOfState& equation,
                                                                    double temperatureKelvin,
                                                                    double liquidFraction) noexcept {
    return equation.specificHeatCapacityJoulesPerKilogramKelvin * temperatureKelvin +
           equation.latentHeatOfFusionJoulesPerKilogram * liquidFraction;
}

[[nodiscard]] inline double compressionLogarithmAtPressure(const MaterialEquationOfState& equation,
                                                           double pressurePascals) noexcept {
    if (equation.referenceBulkModulusPascals > 0.0 && pressurePascals > 0.0) {
        if (equation.bulkModulusPressureDerivative > 0.0) {
            return std::log1p(equation.bulkModulusPressureDerivative * pressurePascals /
                              equation.referenceBulkModulusPascals) /
                   equation.bulkModulusPressureDerivative;
        }
        return pressurePascals / equation.referenceBulkModulusPascals;
    }
    return 0.0;
}

// Anderson-Gruneisen high-pressure thermal expansion factor (V_cold(P) / V_0)^2 = c(P)^2 (delta_T = 1, alpha*rho ~
// const; Anderson 1995; Katsura et al. 2010), yielding strictly constant c_p > 0 and Earth-realistic CMB/core adiabats.
[[nodiscard]] inline double thermalExpansionPressureFactor(const MaterialEquationOfState& equation,
                                                           double pressurePascals) noexcept {
    if (equation.referenceBulkModulusPascals > 0.0 && pressurePascals > 0.0) {
        const double coldCompressionFactor = std::exp(-compressionLogarithmAtPressure(equation, pressurePascals));
        return coldCompressionFactor * coldCompressionFactor;
    }
    return 1.0;
}

// Analytical integral of thermalExpansionPressureFactor(P') = c(P')^2 from 0 to pressurePascals [Pa].
// Satisfies d/dP [thermalExpansionPressureIntegralPascals(P)] == c(P)^2 identically across K' > 0, K' == 2,
// K' == 0, and K0 == 0, making s(P,T) and v(P,T) exact Maxwell conjugates to 53-bit precision.
[[nodiscard]] inline double thermalExpansionPressureIntegralPascals(const MaterialEquationOfState& equation,
                                                                    double pressurePascals) noexcept {
    if (!(pressurePascals > 0.0)) {
        return 0.0;
    }
    if (equation.referenceBulkModulusPascals > 0.0) {
        const double compressionLogarithm = compressionLogarithmAtPressure(equation, pressurePascals);
        const double exponentDifference = equation.bulkModulusPressureDerivative - 2.0;
        if (std::abs(exponentDifference) > 1.0e-8) {
            return (equation.referenceBulkModulusPascals / exponentDifference) *
                   std::expm1(exponentDifference * compressionLogarithm);
        }
        return equation.referenceBulkModulusPascals * compressionLogarithm;
    }
    return pressurePascals;
}

[[nodiscard]] inline double specificVolumeTemperatureDerivativeCubicMetersPerKilogramKelvin(
    const MaterialEquationOfState& equation, double pressurePascals) noexcept {
    return (equation.thermalExpansionCoefficientPerKelvin / equation.referenceDensityKilogramsPerCubicMeter) *
           thermalExpansionPressureFactor(equation, pressurePascals);
}

// Effective melting volume expansion factor at cold compression c(P): positive melting expansion applies uniformly,
// while anomalous negative low-pressure melting contraction (e.g. open-lattice Ice Ih -> liquid H2O, delta_m = -0.083)
// attenuates with compression as delta_m * c(P)^2 so 1 bar ice contracts by -8.3% on melting while high-pressure
// states preserve strict mechanical stability (dV/dP)_U < 0 across 0..1,000 GPa.
[[nodiscard]] inline double effectiveMeltingExpansionAtCompression(const MaterialEquationOfState& equation,
                                                                   double coldCompressionFactor) noexcept {
    return equation.meltingExpansionFraction < 0.0
               ? (equation.meltingExpansionFraction * coldCompressionFactor * coldCompressionFactor)
               : equation.meltingExpansionFraction;
}

[[nodiscard]] inline double meltingExpansionFactorAtCompression(const MaterialEquationOfState& equation,
                                                                double coldCompressionFactor,
                                                                double liquidFraction) noexcept {
    if (!(liquidFraction > 0.0) || equation.meltingExpansionFraction == 0.0) {
        return 1.0;
    }
    return std::exp(effectiveMeltingExpansionAtCompression(equation, coldCompressionFactor) * liquidFraction);
}

// Gibbs-derived Murnaghan density law with Anderson-Gruneisen c(P)^2 thermal expansion:
//   v(P, T, phi) = [exp(delta_melt_eff(P) * phi) * c(P) + alpha0 * (T - T0) * c(P)^2] / rho0
// Preserves strictly constant c_p > 0 everywhere and satisfies (ds/dP)_T = -(dv/dT)_P identically.
[[nodiscard]] inline double densityFromPrecomputedFactorsKilogramsPerCubicMeter(const MaterialEquationOfState& equation,
                                                                                double coldCompressionFactor,
                                                                                double temperatureKelvin,
                                                                                double liquidFraction) noexcept {
    const double meltingFactor = meltingExpansionFactorAtCompression(equation, coldCompressionFactor, liquidFraction);
    const double thermalDeltaVolume = equation.thermalExpansionCoefficientPerKelvin *
                                      (temperatureKelvin - equation.referenceTemperatureKelvin) *
                                      (coldCompressionFactor * coldCompressionFactor);
    const double scaledVolume = std::max(meltingFactor * coldCompressionFactor + thermalDeltaVolume, 1.0e-12);
    return equation.referenceDensityKilogramsPerCubicMeter / scaledVolume;
}

[[nodiscard]] inline double densityKilogramsPerCubicMeter(const MaterialEquationOfState& equation,
                                                          double pressurePascals, double temperatureKelvin,
                                                          double liquidFraction) noexcept {
    const double coldCompressionFactor = std::exp(-compressionLogarithmAtPressure(equation, pressurePascals));
    return densityFromPrecomputedFactorsKilogramsPerCubicMeter(equation, coldCompressionFactor, temperatureKelvin,
                                                               liquidFraction);
}

[[nodiscard]] double specificEntropyJoulesPerKilogramKelvin(const MaterialEquationOfState& equation,
                                                            double pressurePascals, double temperatureKelvin,
                                                            double solidusKelvin, double liquidusKelvin,
                                                            double liquidFraction);

[[nodiscard]] PhaseProperties evaluateMaterialProperties(const MaterialEquationOfState& equation,
                                                         double pressurePascals, double temperatureKelvin);

[[nodiscard]] std::expected<TemperatureRange, ThermodynamicError> evaluateMaterialTemperatureRange(
    const MaterialEquationOfState& equation, double pressurePascals, EvaluationPurpose purpose);

[[nodiscard]] std::expected<ComponentEquilibrium, ThermodynamicError> evaluateMaterialEquilibrium(
    const MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    EvaluationPurpose purpose);
} // namespace derivean::simulation::thermodynamics
