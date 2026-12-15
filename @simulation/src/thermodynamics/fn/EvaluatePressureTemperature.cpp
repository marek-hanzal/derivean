#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <utility>

namespace derivean::simulation::thermodynamics {
namespace {
constexpr double machineEpsilon = std::numeric_limits<double>::epsilon();

std::expected<void, ThermodynamicError> verifyConstraints(const ThermodynamicState& state,
                                                          PhaseConstraints constraints) {
    using enum ThermodynamicFailure;
    const auto fractions = constraints.liquidMassFractions;
    for (auto current = fractions.begin(); current != fractions.end(); ++current) {
        const auto [componentKey, requestedFraction] = *current;
        if (!std::isfinite(requestedFraction) || requestedFraction < 0.0 || requestedFraction > 1.0) {
            return std::unexpected(ThermodynamicError{
                invalidInput, std::format("Invalid liquid mass fraction {}", requestedFraction), {componentKey}});
        }
        if (std::find_if(fractions.begin(), current, [&](const auto& entry) {
                return entry.component == componentKey;
            }) != current) {
            return std::unexpected(
                ThermodynamicError{invalidInput, "Duplicate liquid fraction constraint", {componentKey}});
        }
        const auto found = std::ranges::find(state.components, componentKey, &ComponentPhases::component);
        if (found == state.components.end()) {
            return std::unexpected(
                ThermodynamicError{invalidInput, "No positive mass for liquid fraction constraint", {componentKey}});
        }
        const double mass = found->solidMassKilograms + found->liquidMassKilograms;
        const double actualFraction = found->liquidMassKilograms / mass;
        if (std::abs(requestedFraction - actualFraction) > 16.0 * machineEpsilon) {
            return std::unexpected(
                ThermodynamicError{invalidInput,
                                   std::format("Liquid mass fraction {} contradicts equilibrium fraction {}",
                                               requestedFraction, actualFraction),
                                   {componentKey}});
        }
    }
    if (constraints.internalEnergyJoules) {
        const double requestedEnergy = *constraints.internalEnergyJoules;
        world::CompensatedSum absoluteEnergy;
        for (const auto& phase : state.components) {
            const double mass = phase.solidMassKilograms + phase.liquidMassKilograms;
            world::accumulate(absoluteEnergy, std::abs(mass * phase.specificInternalEnergyJoulesPerKilogram));
        }
        const double scale = std::max(world::combined(absoluteEnergy), std::abs(requestedEnergy));
        if (std::abs(state.internalEnergyJoules - requestedEnergy) > 16.0 * machineEpsilon * scale) {
            return std::unexpected(
                ThermodynamicError{invalidInput, std::format("Equilibrium implies {} J, requested {} J",
                                                             state.internalEnergyJoules, requestedEnergy)});
        }
    }
    return {};
}
} // namespace

std::expected<ThermodynamicState, ThermodynamicError> evaluateAtPressureAndTemperature(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double pressurePascals,
    double temperatureKelvin, PhaseConstraints constraints, EvaluationPurpose purpose) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(pressurePascals) || pressurePascals < 0.0 || !std::isfinite(temperatureKelvin) ||
        temperatureKelvin < 0.0 ||
        (constraints.internalEnergyJoules && !std::isfinite(*constraints.internalEnergyJoules))) {
        return std::unexpected(ThermodynamicError{
            invalidInput, "Require finite pressure >= 0 Pa, temperature >= 0 K and finite optional energy in J"});
    }
    if (purpose != EvaluationPurpose::occupiedVolume &&
        (purpose != EvaluationPurpose::condensedReference || pressurePascals != 0.0)) {
        return std::unexpected(ThermodynamicError{invalidInput, "Condensed reference requires 0 Pa"});
    }
    const auto composition = bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    if (purpose == EvaluationPurpose::occupiedVolume && (pressurePascals < composition->minimumPressurePascals ||
                                                         pressurePascals > composition->maximumPressurePascals)) {
        return std::unexpected(
            ThermodynamicError{unsupportedState,
                               std::format("{} Pa outside occupied range [{}, {}] Pa", pressurePascals,
                                           composition->minimumPressurePascals, composition->maximumPressurePascals),
                               pressureLimitingComponents(*composition, pressurePascals)});
    }
    if (temperatureKelvin > composition->maximumTemperatureKelvin) {
        return std::unexpected(ThermodynamicError{unsupportedState,
                                                  std::format("{} K outside [0, {}] K at {} Pa", temperatureKelvin,
                                                              composition->maximumTemperatureKelvin, pressurePascals),
                                                  temperatureLimitingComponents(*composition, temperatureKelvin)});
    }
    auto state = buildThermodynamicState(*composition, pressurePascals, temperatureKelvin, purpose);
    if (!state) {
        return std::unexpected(state.error());
    }
    if (const auto valid = verifyConstraints(*state, constraints); !valid) {
        auto error = valid.error();
        error.reason = std::format("At {} Pa and {} K, {}", pressurePascals, temperatureKelvin, error.reason);
        return std::unexpected(std::move(error));
    }
    return state;
}
} // namespace derivean::simulation::thermodynamics
