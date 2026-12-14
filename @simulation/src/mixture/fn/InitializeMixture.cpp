#include "mixture/fn/ComponentStates.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics {
namespace mixture {
namespace {
using enum ThermodynamicFailure;

Result<void> applyFractions(const Composition& composition, Equilibria& equilibria, PhaseConstraints constraints) {
    const auto fractions = constraints.liquidMassFractions;
    for (auto current = fractions.begin(); current != fractions.end(); ++current) {
        const auto [key, fraction] = *current;
        if (!(fraction >= 0 && fraction <= 1)) {
            return std::unexpected(
                ThermodynamicError{invalidInput, std::format("Invalid liquid mass fraction {}", fraction), {key}});
        }
        if (std::find_if(fractions.begin(), current, [&](const auto& entry) {
                return entry.component == key;
            }) != current) {
            return std::unexpected(ThermodynamicError{invalidInput, "Duplicate liquid fraction constraint", {key}});
        }
        const auto& constituents = composition.constituents;
        const auto found = std::ranges::find_if(constituents, [&](const auto& part) {
            return part.law->component == key;
        });
        if (found == constituents.end()) {
            return std::unexpected(
                ThermodynamicError{invalidInput, "No positive mass for liquid fraction constraint", {key}});
        }
        auto& equilibrium = equilibria[static_cast<std::size_t>(found - constituents.begin())];
        const double lower = equilibrium.lower.liquidMassFraction;
        const double upper = equilibrium.upper ? equilibrium.upper->liquidMassFraction : lower;
        if (fraction < std::min(lower, upper) || fraction > std::max(lower, upper)) {
            return std::unexpected(ThermodynamicError{
                invalidInput,
                std::format("Liquid mass fraction {} contradicts limits {} and {}", fraction, lower, upper),
                {key}});
        }
        if (upper != lower) {
            const double share = (fraction - lower) / (upper - lower);
            if (equilibrium.intermediateSolid && share < 1) {
                // Some masses have no binary64 liquid kilograms that divide back to the
                // exact maximum fraction. Only the unique maximum energy certifies that endpoint.
                if (constraints.internalEnergyJoules &&
                    fraction == intersectionLiquidKilograms(found->kilograms, upper) / found->kilograms &&
                    equilibrium.upper->specificInternalEnergyJoulesPerKilogram >
                        std::max(equilibrium.lower.specificInternalEnergyJoulesPerKilogram,
                                 equilibrium.intermediateSolid->specificInternalEnergyJoulesPerKilogram) &&
                    std::ranges::count_if(equilibria, [](const auto& state) {
                        return state.upper.has_value();
                    }) == 1) {
                    const auto maximum = sumContributions(composition, equilibria, true);
                    if (!maximum) {
                        return std::unexpected(maximum.error());
                    }
                    if (maximum->internalEnergyJoules == *constraints.internalEnergyJoules) {
                        selectShare(equilibrium, 1.);
                        continue;
                    }
                }
                // Both solids leave the same melt share. Energy still has to distinguish them.
                equilibrium = atIntersectionFraction(equilibrium, fraction);
            } else {
                selectShare(equilibrium, share);
            }
        }
    }
    return {};
}

} // namespace

Result<Balance> resolveEnergy(const Composition& composition, Equilibria& equilibria,
                              std::optional<double> targetJoules) {
    std::vector<std::uint32_t> unresolved;
    bool freeSolid = false;
    for (std::size_t index = 0; index < equilibria.size(); ++index) {
        auto& equilibrium = equilibria[index];
        if (equilibrium.upper) {
            unresolved.push_back(composition.constituents[index].law->component);
            // The hotter state can have less internal energy when expansion work exceeds latent enthalpy.
            if (equilibrium.lower.specificInternalEnergyJoulesPerKilogram >
                equilibrium.upper->specificInternalEnergyJoulesPerKilogram) {
                std::swap(equilibrium.lower, *equilibrium.upper);
            }
            if (auto& middle = equilibrium.intermediateSolid) {
                freeSolid = true;
                if (middle->specificInternalEnergyJoulesPerKilogram <
                    equilibrium.lower.specificInternalEnergyJoulesPerKilogram) {
                    std::swap(*middle, equilibrium.lower);
                } else if (middle->specificInternalEnergyJoulesPerKilogram >
                           equilibrium.upper->specificInternalEnergyJoulesPerKilogram) {
                    std::swap(*middle, *equilibrium.upper);
                }
            }
        }
    }
    if (!targetJoules && !unresolved.empty()) {
        return std::unexpected(ThermodynamicError{
            ambiguousState, "Coexistence requires a phase split or internal energy in J", std::move(unresolved)});
    }
    auto minimum = sumContributions(composition, equilibria);
    if (!minimum || !targetJoules) {
        return minimum;
    }
    const double target = *targetJoules;
    double energyScale = minimum->absoluteContributionsJoules;
    if (!unresolved.empty()) {
        const auto maximum = sumContributions(composition, equilibria, true);
        if (!maximum) {
            return std::unexpected(maximum.error());
        }
        energyScale = std::max(energyScale, maximum->absoluteContributionsJoules);
        const double lower = minimum->internalEnergyJoules;
        const double upper = maximum->internalEnergyJoules;
        if (target < lower || target > upper) {
            return std::unexpected(ThermodynamicError{
                invalidInput, std::format("{} J outside coexistence interval [{}, {}] J", target, lower, upper),
                std::move(unresolved)});
        }
        if (lower == upper || ((freeSolid || unresolved.size() > 1) && target != lower && target != upper)) {
            return std::unexpected(ThermodynamicError{
                ambiguousState, std::format("{} J leaves multiple phase splits", target), std::move(unresolved)});
        }
        const double share = (target - lower) / (upper - lower);
        for (std::size_t index = 0; index < equilibria.size(); ++index) {
            auto& equilibrium = equilibria[index];
            if (!equilibrium.upper) {
                continue;
            }
            if (equilibrium.upper->specificInternalEnergyJoulesPerKilogram ==
                equilibrium.lower.specificInternalEnergyJoulesPerKilogram) {
                return std::unexpected(
                    ThermodynamicError{ambiguousState,
                                       "Coexistence endpoints have identical internal energy in J/kg",
                                       {composition.constituents[index].law->component}});
            }
            if (const auto& middle = equilibrium.intermediateSolid;
                middle &&
                middle->specificInternalEnergyJoulesPerKilogram ==
                    (share == 0 ? equilibrium.lower : *equilibrium.upper).specificInternalEnergyJoulesPerKilogram) {
                return std::unexpected(ThermodynamicError{ambiguousState,
                                                          "Multiple states at the same energy limit in J",
                                                          {composition.constituents[index].law->component}});
            }
            selectShare(equilibrium, share);
        }
        minimum = sumContributions(composition, equilibria);
        if (!minimum) {
            return std::unexpected(minimum.error());
        }
    }
    const double tolerance = 16 * std::numeric_limits<double>::epsilon() * energyScale;
    if (std::abs(minimum->internalEnergyJoules - target) > tolerance) {
        return std::unexpected(ThermodynamicError{
            unresolved.empty() ? invalidInput : numericalFailure,
            std::format("Phase split implies {} J, requested {} J", minimum->internalEnergyJoules, target)});
    }
    return minimum;
}
} // namespace mixture

mixture::Result<ThermodynamicState> evaluateAtPressureAndTemperature(std::span<const world::ComponentMass> components,
                                                                     std::span<const ComponentLaw> laws,
                                                                     double pressurePascals, double temperatureKelvin,
                                                                     PhaseConstraints constraints,
                                                                     EvaluationPurpose purpose) {
    using enum ThermodynamicFailure;
    if (!std::isfinite(pressurePascals) || pressurePascals < 0 || !std::isfinite(temperatureKelvin) ||
        temperatureKelvin <= 0 ||
        (constraints.internalEnergyJoules && !std::isfinite(*constraints.internalEnergyJoules))) {
        return std::unexpected(ThermodynamicError{
            invalidInput, "Require finite pressure ≥ 0 Pa, temperature > 0 K and finite optional energy in J"});
    }
    if (purpose != EvaluationPurpose::occupiedVolume &&
        (purpose != EvaluationPurpose::condensedReference || pressurePascals != 0)) {
        return std::unexpected(ThermodynamicError{invalidInput, "Condensed reference requires 0 Pa"});
    }
    auto composition = mixture::bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    const auto range = mixture::commonRange(*composition, pressurePascals, purpose, temperatureKelvin);
    if (!range) {
        return std::unexpected(range.error());
    }
    auto equilibria = mixture::evaluateComponents(*composition, pressurePascals, temperatureKelvin, purpose);
    if (!equilibria) {
        return std::unexpected(equilibria.error());
    }
    if (auto applied = mixture::applyFractions(*composition, *equilibria, constraints); !applied) {
        return std::unexpected(applied.error());
    }
    const auto balance = mixture::resolveEnergy(*composition, *equilibria, constraints.internalEnergyJoules);
    if (!balance) {
        auto error = balance.error();
        error.reason = std::format("At {} Pa and {} K, {}", pressurePascals, temperatureKelvin, error.reason);
        return std::unexpected(std::move(error));
    }
    return mixture::reportState(*composition, pressurePascals, temperatureKelvin, *equilibria, *balance, purpose);
}
} // namespace derivean::simulation::thermodynamics
