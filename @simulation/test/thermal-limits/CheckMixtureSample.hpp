#pragma once

#include "SimulationTestSupport.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

#include <algorithm>
#include <array>
#include <format>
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

inline void checkRecovery(int& failures, std::span<const world::ComponentMass, 2> masses, const MaterialLaws& laws,
                          const ThermodynamicState& initial) {
    const auto volume = initial.volumeCubicMeters;
    const auto energy = initial.internalEnergyJoules;
    const auto result = recoverFromVolumeAndEnergy(masses, laws, volume, energy);
    const auto inputs =
        std::format("Fe {} kg, Mg2SiO4 {} kg, {} m^3, {} J, expected {} Pa, {} K", masses[0].kilograms,
                    masses[1].kilograms, volume, energy, initial.pressurePascals, initial.temperatureKelvin);
    if (!result) {
        requireSimulationCondition(failures, false, (inputs + " | recovery failed: " + result.error().reason).c_str());
        return;
    }
    const auto* description = inputs.c_str();
    // Invert the local (V,U) Jacobian on the 22 smooth probes. Centred differences at 10 kPa and 0.001 K
    // and half those steps propagate the 32/256 epsilon residual budgets (docs/mixture.md) to at most
    // 0.0014 Pa through 10 GPa, 1.15e-13 of pressure above that, and 1.30e-9 K. Round up for arithmetic.
    const double pressureTolerance = std::max(0.002, 1.5e-13 * initial.pressurePascals);
    requireSimulationNear(failures, description, result->pressurePascals, initial.pressurePascals, pressureTolerance,
                          "Pa");
    requireSimulationNear(failures, description, result->temperatureKelvin, initial.temperatureKelvin, 2e-9, "K");
    requireSimulationCondition(failures,
                               result->purpose == EvaluationPurpose::occupiedVolume &&
                                   result->volumeCubicMeters == volume && result->internalEnergyJoules == energy &&
                                   result->densityKilogramsPerCubicMeter == initial.densityKilogramsPerCubicMeter,
                               description);
    // T dS = dU + p dV. Even at 150 GPa the two residual budgets contribute under 4e-10 J/K.
    requireSimulationNear(failures, description, result->specificEntropyJoulesPerKilogramKelvin,
                          initial.specificEntropyJoulesPerKilogramKelvin, 1e-9, "J/(kg K)");
    requireSimulationCondition(failures, result->components.size() == masses.size(), description);
    if (result->components.size() != masses.size()) {
        return;
    }
    double phaseVolume = 0;
    for (std::size_t index = 0; index < masses.size(); ++index) {
        const auto& before = initial.components[index];
        const auto& after = result->components[index];
        const double mass = masses[index].kilograms;
        const auto component = std::format("{} | component {}", inputs, before.component);
        requireSimulationCondition(failures, after.component == before.component, component.c_str());
        requireSimulationNear(failures, component.c_str(), after.solidMassKilograms + after.liquidMassKilograms, mass,
                              32 * std::numeric_limits<double>::epsilon() * mass, "kg");
        phaseVolume += after.solidVolumeCubicMeters + after.liquidVolumeCubicMeters;
        // The same perturbations give at most 1.32e-13 of component mass and 1.70e-13 of component volume.
        const double volumeTolerance = 2.5e-13 * (before.solidVolumeCubicMeters + before.liquidVolumeCubicMeters);
        requireSimulationNear(failures, component.c_str(), after.liquidMassKilograms, before.liquidMassKilograms,
                              2.5e-13 * mass, "kg liquid");
        requireSimulationNear(failures, component.c_str(), after.solidVolumeCubicMeters, before.solidVolumeCubicMeters,
                              volumeTolerance, "m^3 solid");
        requireSimulationNear(failures, component.c_str(), after.liquidVolumeCubicMeters,
                              before.liquidVolumeCubicMeters, volumeTolerance, "m^3 liquid");
    }
    requireSimulationNear(failures, description, phaseVolume, volume,
                          32 * std::numeric_limits<double>::epsilon() * volume, "m^3 from recovered phases");
}

// One kilogram. Evaluate the two component laws separately from the mixture solver, in their own references.
inline std::optional<ThermodynamicState> sample(int& failures, const MaterialLaws& laws, double ironFraction,
                                                double pressurePascals, double temperatureKelvin,
                                                EvaluationPurpose purpose) {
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
        requireSimulationCondition(failures, false, inputs);
        return std::nullopt;
    }
    if (iron->upper || silicate->upper) {
        requireSimulationCondition(failures, false, inputs);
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
    if (purpose == EvaluationPurpose::occupiedVolume) {
        checkRecovery(failures, masses, laws, *state);
    }
    return *state;
}
} // namespace derivean::simulation::test::thermalLimits
