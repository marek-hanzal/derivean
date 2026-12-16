#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics {
namespace {
bool isValidCurve(const SimonGlatzelCurve& curve) {
    return std::isfinite(curve.referenceTemperatureKelvin) && curve.referenceTemperatureKelvin > 0.0 &&
           std::isfinite(curve.pressureScalePascals) && curve.pressureScalePascals >= 0.0 &&
           std::isfinite(curve.exponent) && curve.exponent >= 0.0;
}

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

bool isValidMaterialEquationOfState(const MaterialEquationOfState& equation) {
    const bool liquidusValid = !equation.liquidus || isValidCurve(*equation.liquidus);
    const bool thermalValid =
        std::isfinite(equation.thermalConductivityWattsPerMeterKelvin) &&
        equation.thermalConductivityWattsPerMeterKelvin >= 0.0 && std::isfinite(equation.surfaceThermalEmissivity) &&
        equation.surfaceThermalEmissivity >= 0.0 && equation.surfaceThermalEmissivity <= 1.0 &&
        std::isfinite(equation.surfaceBondAlbedo) && equation.surfaceBondAlbedo >= 0.0 &&
        equation.surfaceBondAlbedo <= 1.0 && std::isfinite(equation.radiogenicReferenceAgeSeconds) &&
        equation.radiogenicReferenceAgeSeconds >= 0.0;
    const bool mobilityValid =
        std::isfinite(equation.liquidViscosityPascalSeconds) && equation.liquidViscosityPascalSeconds >= 0.0 &&
        std::isfinite(equation.solidReferenceViscosityPascalSeconds) &&
        equation.solidReferenceViscosityPascalSeconds >= 0.0 &&
        std::isfinite(equation.solidActivationEnergyJoulesPerMole) &&
        equation.solidActivationEnergyJoulesPerMole >= 0.0 &&
        std::isfinite(equation.activationVolumeCubicMetersPerMole) &&
        equation.activationVolumeCubicMetersPerMole >= 0.0 && std::isfinite(equation.solidReferenceTemperatureKelvin) &&
        equation.solidReferenceTemperatureKelvin >= 0.0 && std::isfinite(equation.solidReferencePressurePascals) &&
        equation.solidReferencePressurePascals >= 0.0 &&
        (!(equation.liquidViscosityPascalSeconds > 0.0 && equation.solidReferenceViscosityPascalSeconds > 0.0) ||
         equation.solidReferenceViscosityPascalSeconds >= equation.liquidViscosityPascalSeconds) &&
        std::isfinite(equation.meltPercolationThreshold) && equation.meltPercolationThreshold >= 0.0 &&
        equation.meltPercolationThreshold <= 1.0 && std::isfinite(equation.characteristicDropletDiameterMeters) &&
        equation.characteristicDropletDiameterMeters >= 0.0;
    const bool brittleValid = std::isfinite(equation.internalFrictionCoefficient) &&
                              equation.internalFrictionCoefficient >= 0.0 && std::isfinite(equation.cohesionPascals) &&
                              equation.cohesionPascals >= 0.0;
    if (!thermalValid || !mobilityValid || !brittleValid) {
        return false;
    }
    for (const auto& isotope : equation.radiogenicIsotopes) {
        if (!std::isfinite(isotope.presentHeatProductionWattsPerKilogram) ||
            isotope.presentHeatProductionWattsPerKilogram < 0.0 || !std::isfinite(isotope.halfLifeSeconds) ||
            isotope.halfLifeSeconds < 0.0) {
            return false;
        }
        if (isotope.presentHeatProductionWattsPerKilogram > 0.0 && !(isotope.halfLifeSeconds > 0.0)) {
            return false;
        }
    }
    return isValidCurve(equation.solidus) && liquidusValid && std::isfinite(equation.meltingBandKelvin) &&
           equation.meltingBandKelvin > 0.0 && std::isfinite(equation.specificHeatCapacityJoulesPerKilogramKelvin) &&
           equation.specificHeatCapacityJoulesPerKilogramKelvin > 0.0 &&
           std::isfinite(equation.latentHeatOfFusionJoulesPerKilogram) &&
           equation.latentHeatOfFusionJoulesPerKilogram >= 0.0 &&
           std::isfinite(equation.referenceDensityKilogramsPerCubicMeter) &&
           equation.referenceDensityKilogramsPerCubicMeter > 0.0 &&
           std::isfinite(equation.referenceBulkModulusPascals) && equation.referenceBulkModulusPascals >= 0.0 &&
           std::isfinite(equation.bulkModulusPressureDerivative) && equation.bulkModulusPressureDerivative >= 0.0 &&
           std::isfinite(equation.thermalExpansionCoefficientPerKelvin) &&
           equation.thermalExpansionCoefficientPerKelvin >= 0.0 && std::isfinite(equation.meltingExpansionFraction) &&
           equation.meltingExpansionFraction >= 0.0 && std::isfinite(equation.referenceTemperatureKelvin) &&
           equation.referenceTemperatureKelvin > 0.0 && std::isfinite(equation.maximumPressurePascals) &&
           equation.maximumPressurePascals >= 0.0 && std::isfinite(equation.maximumTemperatureKelvin) &&
           equation.maximumTemperatureKelvin > 0.0;
}

double solidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals) {
    return evaluateSimonGlatzelCurve(equation.solidus, pressurePascals);
}

double liquidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals) {
    const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
    const double minimumLiquidusKelvin = solidusKelvin + equation.meltingBandKelvin;
    if (equation.liquidus) {
        return std::max(evaluateSimonGlatzelCurve(*equation.liquidus, pressurePascals), minimumLiquidusKelvin);
    }
    return minimumLiquidusKelvin;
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

double densityKilogramsPerCubicMeter(const MaterialEquationOfState& equation, double pressurePascals,
                                     double temperatureKelvin, double liquidFraction) {
    double compressionLogarithm = 0.0;
    if (equation.referenceBulkModulusPascals > 0.0 && pressurePascals > 0.0) {
        if (equation.bulkModulusPressureDerivative > 0.0) {
            compressionLogarithm = std::log1p(equation.bulkModulusPressureDerivative * pressurePascals /
                                              equation.referenceBulkModulusPascals) /
                                   equation.bulkModulusPressureDerivative;
        } else {
            compressionLogarithm = pressurePascals / equation.referenceBulkModulusPascals;
        }
    }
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
    const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
    const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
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
    const double solidusKelvin = solidusTemperatureKelvin(equation, pressurePascals);
    const double liquidusKelvin = liquidusTemperatureKelvin(equation, pressurePascals);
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
