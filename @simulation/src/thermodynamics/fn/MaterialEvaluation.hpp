#pragma once
#include "thermodynamics/schema/ComponentEquilibrium.hpp"
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/PhaseProperties.hpp"
#include "thermodynamics/schema/TemperatureRange.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <utility>

namespace derivean::simulation::thermodynamics {
[[nodiscard]] bool isValidMaterialEquationOfState(const MaterialEquationOfState& equation);

[[nodiscard]] double solidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals);

[[nodiscard]] double liquidusTemperatureKelvin(const MaterialEquationOfState& equation, double pressurePascals);

[[nodiscard]] std::pair<double, double> solidusAndLiquidusTemperaturesKelvin(const MaterialEquationOfState& equation,
                                                                             double pressurePascals);

[[nodiscard]] double liquidMassFraction(double temperatureKelvin, double solidusKelvin, double liquidusKelvin);

[[nodiscard]] double specificInternalEnergyJoulesPerKilogram(const MaterialEquationOfState& equation,
                                                             double temperatureKelvin, double liquidFraction);

[[nodiscard]] double compressionLogarithmAtPressure(const MaterialEquationOfState& equation,
                                                    double pressurePascals) noexcept;

[[nodiscard]] double densityKilogramsPerCubicMeter(const MaterialEquationOfState& equation, double pressurePascals,
                                                   double temperatureKelvin, double liquidFraction);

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
