#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics {
namespace {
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

double specificEntropyJoulesPerKilogramKelvin(const MaterialEquationOfState& equation, double pressurePascals,
                                              double temperatureKelvin, double solidusKelvin, double liquidusKelvin,
                                              double liquidFraction) {
    (void)solidusKelvin;
    (void)liquidusKelvin;
    const double clampedTemperatureKelvin = std::max(temperatureKelvin, 1.0);
    // Use constant zero-pressure reference melting temperature for Delta s_fus = L / T_m(0) so pure solid (phi = 0)
    // and pure liquid (phi = 1) both obey exact Maxwell identity (ds/dP)_T == -(dv/dT)_P without spurious dT_m/dP
    // drift.
    const auto [referenceSolidusKelvin, referenceLiquidusKelvin] = solidusAndLiquidusTemperaturesKelvin(equation, 0.0);
    const double meanReferenceMeltingTemperatureKelvin = 0.5 * (referenceSolidusKelvin + referenceLiquidusKelvin);
    const double thermalEntropy = equation.specificHeatCapacityJoulesPerKilogramKelvin *
                                  std::log(clampedTemperatureKelvin / equation.referenceTemperatureKelvin);
    const double latentEntropy =
        meanReferenceMeltingTemperatureKelvin > 0.0
            ? equation.latentHeatOfFusionJoulesPerKilogram * liquidFraction / meanReferenceMeltingTemperatureKelvin
            : 0.0;
    const double pressureEntropy =
        (equation.thermalExpansionCoefficientPerKelvin / equation.referenceDensityKilogramsPerCubicMeter) *
        thermalExpansionPressureIntegralPascals(equation, pressurePascals);
    return thermalEntropy + latentEntropy - pressureEntropy;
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
        const double effectiveMeltingExpansion =
            equation.meltingExpansionFraction < 0.0
                ? (equation.meltingExpansionFraction * thermalExpansionPressureFactor(equation, pressurePascals))
                : equation.meltingExpansionFraction;
        const double liquidWeight = liquidFraction * std::exp(effectiveMeltingExpansion);
        solidSpecificVolume = specificVolume * (solidWeight / (solidWeight + liquidWeight));
        liquidSpecificVolume = specificVolume - solidSpecificVolume;
    }

    const double specificEnergy = specificInternalEnergyJoulesPerKilogram(equation, temperatureKelvin, liquidFraction);
    const double specificEntropy = specificEntropyJoulesPerKilogramKelvin(
        equation, pressurePascals, temperatureKelvin, solidusKelvin, liquidusKelvin, liquidFraction);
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
