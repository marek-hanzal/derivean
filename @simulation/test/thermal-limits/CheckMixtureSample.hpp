#pragma once

#include "SimulationTestSupport.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

#include <array>
#include <limits>
#include <optional>

namespace derivean::simulation::test::thermalLimits {
using namespace thermodynamics;

using MaterialLaws = std::array<ComponentLaw, 2>;

inline auto composition(double ironFraction) {
    return std::array{world::ComponentMass{ironComponent, ironFraction},
                      world::ComponentMass{forsteriteComponent, 1 - ironFraction}};
}

inline void requireUnsupported(int& failures, const std::expected<ThermodynamicState, ThermodynamicError>& result,
                               const char* inputs) {
    requireSimulationCondition(failures,
                               !result && result.error().failure == ThermodynamicFailure::unsupportedState &&
                                   !result.error().reason.empty(),
                               inputs);
    if (!result && currentTest.verbose) {
        std::printf("%s | %s\n", inputs, result.error().reason.c_str());
    }
}

// One kilogram. Evaluate the two component laws separately from the mixture solver, in their own references.
inline std::optional<ThermodynamicState> sample(int& failures, const MaterialLaws& laws, double ironFraction,
                                                double pressurePascals, double temperatureKelvin,
                                                EvaluationPurpose purpose, bool requireCoverage = true) {
    const auto masses = composition(ironFraction);
    const auto iron = laws[0].evaluate(pressurePascals, temperatureKelvin, purpose);
    const auto silicate = laws[1].evaluate(pressurePascals, temperatureKelvin, purpose);
    const auto state = evaluateAtPressureAndTemperature(masses, laws, pressurePascals, temperatureKelvin, {}, purpose);
    char inputs[256];
    std::snprintf(inputs, sizeof(inputs), "Fe %.2f kg, Mg2SiO4 %.2f kg, %.12g Pa, %.8g K, %s", ironFraction,
                  masses[1].kilograms, pressurePascals, temperatureKelvin,
                  purpose == EvaluationPurpose::occupiedVolume ? "occupied" : "reference");
    if (!iron || !silicate) {
        if (!iron) {
            std::printf("[UNCOVERED] %s | Fe: %s\n", inputs, iron.error().reason.c_str());
        }
        if (!silicate) {
            std::printf("[UNCOVERED] %s | Mg2SiO4: %s\n", inputs, silicate.error().reason.c_str());
        }
        requireSimulationCondition(failures,
                                   !requireCoverage &&
                                       (iron || iron.error().failure == ThermodynamicFailure::unsupportedState) &&
                                       (silicate || silicate.error().failure == ThermodynamicFailure::unsupportedState),
                                   inputs);
        requireUnsupported(failures, state, inputs);
        return std::nullopt;
    }
    if (iron->upper || silicate->upper) {
        requireSimulationCondition(
            failures, !requireCoverage && !state && state.error().failure == ThermodynamicFailure::ambiguousState,
            inputs);
        std::printf("[BOUNDARY] %s | needs an additional constraint\n", inputs);
        return std::nullopt;
    }
    requireSimulationCondition(failures,
                               state && state->purpose == purpose && state->pressurePascals == pressurePascals &&
                                   state->temperatureKelvin == temperatureKelvin && state->components.size() == 2,
                               inputs);
    if (!state || state->components.size() != 2) {
        if (!state) {
            std::fprintf(stderr, "%s | %s\n", inputs, state.error().reason.c_str());
        }
        return std::nullopt;
    }

    // Two products plus a sum, with allowance for the order of per-phase summation and density division.
    constexpr double relativeTolerance = 32 * std::numeric_limits<double>::epsilon();
    const std::array properties{iron->lower, silicate->lower};
    double volume = 0;
    double energy = 0;
    double entropy = 0;
    double energyMagnitude = 0;
    double entropyMagnitude = 0;
    for (std::size_t index = 0; index < masses.size(); ++index) {
        const double mass = masses[index].kilograms;
        const auto& phases = state->components[index];
        const auto& component = properties[index];
        requireSimulationCondition(failures, phases.component == masses[index].component, inputs);
        requireSimulationNear(failures, inputs, phases.liquidMassKilograms + phases.solidMassKilograms, mass,
                              relativeTolerance * mass, "kg");
        requireSimulationNear(failures, inputs, phases.liquidMassKilograms, mass * component.liquidMassFraction,
                              relativeTolerance * mass, "kg liquid");
        const double solidVolume = mass * component.solidVolumeCubicMetersPerKilogram;
        const double liquidVolume = mass * component.liquidVolumeCubicMetersPerKilogram;
        const double volumeTolerance = relativeTolerance * (solidVolume + liquidVolume);
        requireSimulationNear(failures, inputs, phases.solidVolumeCubicMeters, solidVolume, volumeTolerance,
                              "m^3 solid");
        requireSimulationNear(failures, inputs, phases.liquidVolumeCubicMeters, liquidVolume, volumeTolerance,
                              "m^3 liquid");
        volume += solidVolume + liquidVolume;
        energy += mass * component.specificInternalEnergyJoulesPerKilogram;
        entropy += mass * component.specificEntropyJoulesPerKilogramKelvin;
        energyMagnitude += mass * std::abs(component.specificInternalEnergyJoulesPerKilogram);
        entropyMagnitude += mass * std::abs(component.specificEntropyJoulesPerKilogramKelvin);
    }
    requireSimulationNear(failures, inputs, state->volumeCubicMeters, volume, relativeTolerance * volume, "m^3");
    requireSimulationNear(failures, inputs, state->densityKilogramsPerCubicMeter, 1 / volume,
                          relativeTolerance / volume, "kg/m^3");
    requireSimulationNear(failures, inputs, state->internalEnergyJoules, energy,
                          relativeTolerance * energyMagnitude + std::numeric_limits<double>::denorm_min(), "J");
    requireSimulationNear(failures, inputs, state->specificEntropyJoulesPerKilogramKelvin, entropy,
                          relativeTolerance * entropyMagnitude + std::numeric_limits<double>::denorm_min(), "J/(kg K)");
    if (currentTest.verbose) {
        std::printf("%s | density %.9g kg/m^3, energy %.10g J, entropy %.10g J/(kg K), liquid %.9g / %.9g kg\n", inputs,
                    state->densityKilogramsPerCubicMeter, state->internalEnergyJoules,
                    state->specificEntropyJoulesPerKilogramKelvin, state->components[0].liquidMassKilograms,
                    state->components[1].liquidMassKilograms);
    }
    return *state;
}
} // namespace derivean::simulation::test::thermalLimits
