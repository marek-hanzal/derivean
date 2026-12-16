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

[[nodiscard]] inline double densityKilogramsPerCubicMeter(const MaterialEquationOfState& equation,
                                                          double pressurePascals, double temperatureKelvin,
                                                          double liquidFraction) noexcept {
    const double compressionLogarithm = compressionLogarithmAtPressure(equation, pressurePascals);
    const double thermalExponent =
        -equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin) -
        equation.meltingExpansionFraction * liquidFraction;
    return equation.referenceDensityKilogramsPerCubicMeter * std::exp(compressionLogarithm + thermalExponent);
}

[[nodiscard]] double specificEntropyJoulesPerKilogramKelvin(const MaterialEquationOfState& equation,
                                                            double temperatureKelvin, double solidusKelvin,
                                                            double liquidusKelvin, double liquidFraction);

[[nodiscard]] PhaseProperties evaluateMaterialProperties(const MaterialEquationOfState& equation,
                                                         double pressurePascals, double temperatureKelvin);

[[nodiscard]] std::expected<TemperatureRange, ThermodynamicError> evaluateMaterialTemperatureRange(
    const MaterialEquationOfState& equation, double pressurePascals, EvaluationPurpose purpose);

[[nodiscard]] std::expected<ComponentEquilibrium, ThermodynamicError> evaluateMaterialEquilibrium(
    const MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    EvaluationPurpose purpose);
} // namespace derivean::simulation::thermodynamics
