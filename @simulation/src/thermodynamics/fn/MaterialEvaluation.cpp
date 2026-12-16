#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics {
namespace {
double evaluateSimonGlatzelCurve(const SimonGlatzelCurve& curve, double pressurePascals) {
    if (curve.pressureScalePascals > 0.0 && curve.exponent > 0.0 && pressurePascals > 0.0) {
        return curve.referenceTemperatureKelvin *
               std::exp(curve.exponent * std::log1p(pressurePascals / curve.pressureScalePascals));
    }
    return curve.referenceTemperatureKelvin;
}

std::expected<void, ThermodynamicError> validatePressure(const MaterialEquationOfState& equation,
                                                         double pressurePascals, EvaluationPurpose purpose) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(pressurePascals) || pressurePascals < 0.0) {
        return std::unexpected(
            ThermodynamicError{invalidInput,
                               std::format("Require finite pressure >= 0 Pa, got {} Pa", pressurePascals),
                               {equation.component}});
    }
    if (purpose == EvaluationPurpose::condensedReference && pressurePascals != 0.0) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "Condensed reference requires 0 Pa", {equation.component}});
    }
    if (purpose != EvaluationPurpose::occupiedVolume && purpose != EvaluationPurpose::condensedReference) {
        return std::unexpected(ThermodynamicError{invalidInput, "Unknown evaluation purpose", {equation.component}});
    }
    if (pressurePascals > equation.maximumPressurePascals) {
        return std::unexpected(ThermodynamicError{unsupportedState,
                                                  std::format("{} Pa exceeds maximum supported pressure {} Pa",
                                                              pressurePascals, equation.maximumPressurePascals),
                                                  {equation.component}});
    }
    return {};
}
} // namespace

std::pair<double, double> solidusAndLiquidusTemperaturesKelvin(const MaterialEquationOfState& equation,
                                                               double pressurePascals) {
    const double solidusKelvin = evaluateSimonGlatzelCurve(equation.solidus, pressurePascals);
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    if (equation.liquidus) {
        return {solidusKelvin,
                std::max(evaluateSimonGlatzelCurve(*equation.liquidus, pressurePascals), minimumLiquidusKelvin)};
    }
    return {solidusKelvin, minimumLiquidusKelvin};
}

double solidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals) {
    return evaluateSimonGlatzelCurve(equation.solidus, pressurePascals);
}

double liquidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals) {
    return solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals).second;
}

double liquidMassFraction(double temperatureKelvin, double solidusKelvin, double liquidusKelvin) {
    if (temperatureKelvin <= solidusKelvin) {
        return 0.0;
    }
    if (temperatureKelvin >= liquidusKelvin) {
        return 1.0;
    }
    return (temperatureKelvin - solidusKelvin) / (liquidusKelvin - solidusKelvin);
}

double specificInternalEnergyJoulesPerKilogram(const MaterialEquationOfState& equation, double temperatureKelvin,
                                               double liquidFraction) {
    return equation.specificHeatCapacityJoulesPerKilogramKelvin * temperatureKelvin +
           equation.latentHeatOfFusionJoulesPerKilogram * liquidFraction;
}

double compressionLogarithmAtPressure(const MaterialEquationOfState& equation, double pressurePascals) noexcept {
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

double densityKilogramsPerCubicMeter(const MaterialEquationOfState& equation, double pressurePascals,
                                     double temperatureKelvin, double liquidFraction) {
    const double compressionLogarithm = compressionLogarithmAtPressure(equation, pressurePascals);
    const double thermalExponent =
        -equation.thermalExpansionCoefficientPerKelvin * (temperatureKelvin - equation.referenceTemperatureKelvin) -
        equation.meltingExpansionFraction * liquidFraction;
    return equation.referenceDensityKilogramsPerCubicMeter * std::exp(compressionLogarithm + thermalExponent);
}

double specificEntropyJoulesPerKilogramKelvin(const MaterialEquationOfState& equation, double temperatureKelvin,
                                              double solidusKelvin, double liquidusKelvin, double liquidFraction) {
    const double clampedTemperatureKelvin = std::max(temperatureKelvin, 1.0);
    const double meanMeltingTemperatureKelvin = 0.5 * (solidusKelvin + liquidusKelvin);
    const double thermalEntropy = equation.specificHeatCapacityJoulesPerKilogramKelvin *
                                  std::log(clampedTemperatureKelvin / equation.referenceTemperatureKelvin);
    const double latentEntropy = meanMeltingTemperatureKelvin > 0.0 ? equation.latentHeatOfFusionJoulesPerKilogram *
                                                                          liquidFraction / meanMeltingTemperatureKelvin
                                                                    : 0.0;
    return thermalEntropy + latentEntropy;
}

PhaseProperties evaluateMaterialProperties(const MaterialEquationOfState& equation, double pressurePascals,
                                           double temperatureKelvin) {
    const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
    const double liquidFraction = liquidMassFraction(temperatureKelvin, solidusKelvin, liquidusKelvin);
    const double density = densityKilogramsPerCubicMeter(equation, pressurePascals, temperatureKelvin, liquidFraction);
    const double specificVolume = 1.0 / density;

    double solidSpecificVolume = 0.0;
    double liquidSpecificVolume = 0.0;
    if (liquidFraction <= 0.0) {
        solidSpecificVolume = specificVolume;
    } else if (liquidFraction >= 1.0) {
        liquidSpecificVolume = specificVolume;
    } else {
        const double solidWeight = 1.0 - liquidFraction;
        const double liquidWeight = liquidFraction * std::exp(equation.meltingExpansionFraction);
        solidSpecificVolume = specificVolume * (solidWeight / (solidWeight + liquidWeight));
        liquidSpecificVolume = specificVolume - solidSpecificVolume;
    }

    const double specificEnergy = specificInternalEnergyJoulesPerKilogram(equation, temperatureKelvin, liquidFraction);
    const double specificEntropy = specificEntropyJoulesPerKilogramKelvin(equation, temperatureKelvin, solidusKelvin,
                                                                          liquidusKelvin, liquidFraction);
    return {liquidFraction, solidSpecificVolume, liquidSpecificVolume, specificEnergy, specificEntropy};
}

std::expected<TemperatureRange, ThermodynamicError> evaluateMaterialTemperatureRange(
    const MaterialEquationOfState& equation, double pressurePascals, EvaluationPurpose purpose) {
    if (const auto valid = validatePressure(equation, pressurePascals, purpose); !valid) {
        return std::unexpected(valid.error());
    }
    TemperatureRange range{0.0, equation.maximumTemperatureKelvin, {}};
    const auto [solidusKelvin, liquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, pressurePascals);
    if (solidusKelvin > 0.0 && solidusKelvin < equation.maximumTemperatureKelvin) {
        range.transitionTemperaturesKelvin.push_back(solidusKelvin);
    }
    if (liquidusKelvin > solidusKelvin && liquidusKelvin < equation.maximumTemperatureKelvin) {
        range.transitionTemperaturesKelvin.push_back(liquidusKelvin);
    }
    return range;
}

std::expected<ComponentEquilibrium, ThermodynamicError> evaluateMaterialEquilibrium(
    const MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    EvaluationPurpose purpose) {
    using enum ThermodynamicFailure;
    if (const auto valid = validatePressure(equation, pressurePascals, purpose); !valid) {
        return std::unexpected(valid.error());
    }
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin < 0.0) {
        return std::unexpected(
            ThermodynamicError{invalidInput,
                               std::format("Require finite temperature >= 0 K, got {} K", temperatureKelvin),
                               {equation.component}});
    }
    if (temperatureKelvin > equation.maximumTemperatureKelvin) {
        return std::unexpected(ThermodynamicError{unsupportedState,
                                                  std::format("{} K exceeds maximum supported temperature {} K",
                                                              temperatureKelvin, equation.maximumTemperatureKelvin),
                                                  {equation.component}});
    }
    return ComponentEquilibrium{evaluateMaterialProperties(equation, pressurePascals, temperatureKelvin)};
}
} // namespace derivean::simulation::thermodynamics
