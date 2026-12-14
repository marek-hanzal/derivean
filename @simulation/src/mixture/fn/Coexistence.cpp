#include "mixture/fn/PressureTrial.hpp"
#include "mixture/schema/Transition.hpp"
#include <format>

namespace derivean::simulation::thermodynamics::mixture {
namespace {
Result<PressureTrial> applyShares(const Composition& composition, PressureTrial trial, std::span<const double> shares) {
    for (std::size_t index = 0; index < shares.size(); ++index) {
        auto& equilibrium = trial.equilibria[index];
        if (equilibrium.upper) {
            selectShare(equilibrium, shares[index]);
        }
    }
    const auto balance = sumContributions(composition, trial.equilibria);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    trial.balance = *balance;
    return trial;
}

// Given a fixed amount of latent enthalpy, consume it first on the smallest (or largest)
// volume per joule. Moving a joule away from that order cannot improve the extremum.
std::vector<double> extremeShares(const std::vector<Transition>& transitions, std::size_t count, double remainingJoules,
                                  bool reverse) {
    std::vector<double> shares(count);
    for (std::size_t index = 0; index < transitions.size(); ++index) {
        const auto& transition = transitions[reverse ? transitions.size() - index - 1 : index];
        const double consumed = std::min(remainingJoules, transition.enthalpyJoules);
        shares[transition.componentIndex] = consumed / transition.enthalpyJoules;
        remainingJoules -= consumed;
    }
    return shares;
}

bool tiedAtCut(const std::vector<Transition>& transitions, const std::vector<double>& shares) {
    for (std::size_t index = 1; index < transitions.size(); ++index) {
        const auto& first = transitions[index - 1];
        const auto& second = transitions[index];
        const auto left = shares[first.componentIndex];
        const auto right = shares[second.componentIndex];
        if (first.cubicMetersPerJoule == second.cubicMetersPerJoule &&
            !((left == 0 && right == 0) || (left == 1 && right == 1))) {
            return true;
        }
    }
    return false;
}
} // namespace

Result<PressureTrial> solveCoexistence(const Composition& composition, Inventory inventory, double pressurePascals,
                                       PressureTrial trial, const Balance& upper) {
    const double required = -enthalpyResidual(trial.balance, inventory, pressurePascals);
    const double excess = enthalpyResidual(upper, inventory, pressurePascals);
    std::vector<Transition> transitions;
    for (std::size_t index = 0; index < trial.equilibria.size(); ++index) {
        const auto& [cold, hot] = trial.equilibria[index];
        if (!hot) {
            continue;
        }
        const auto& [law, kilograms] = composition.constituents[index];
        const double volumeChange = (hot->solidVolumeCubicMetersPerKilogram - cold.solidVolumeCubicMetersPerKilogram) +
                                    (hot->liquidVolumeCubicMetersPerKilogram - cold.liquidVolumeCubicMetersPerKilogram);
        const double enthalpyChange =
            std::fma(pressurePascals, volumeChange,
                     hot->specificInternalEnergyJoulesPerKilogram - cold.specificInternalEnergyJoulesPerKilogram);
        if (!(enthalpyChange > 0) || !(kilograms * enthalpyChange > 0) || !std::isfinite(kilograms * enthalpyChange)) {
            return std::unexpected(
                ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                   std::format("Invalid transition enthalpy {} J/kg at {} Pa and {} K", enthalpyChange,
                                               pressurePascals, trial.temperatureKelvin),
                                   {law->component}});
        }
        transitions.push_back({index, kilograms * enthalpyChange, volumeChange / enthalpyChange});
    }
    const std::size_t count = trial.equilibria.size();
    if (required == 0 && excess == 0) {
        return std::unexpected(
            ThermodynamicError{ThermodynamicFailure::numericalFailure, "Unresolvable mixture enthalpy jump in J"});
    }
    if (transitions.size() == 1 || required == 0 || excess == 0) {
        return applyShares(composition, std::move(trial), std::vector<double>(count, required / (required + excess)));
    }

    std::ranges::sort(transitions, {}, &Transition::cubicMetersPerJoule);
    auto minimumShares = extremeShares(transitions, count, required, false);
    const auto maximumShares = extremeShares(transitions, count, required, true);
    auto minimum = applyShares(composition, trial, minimumShares);
    auto maximum = applyShares(composition, trial, maximumShares);
    if (!minimum || !maximum) {
        return std::unexpected(!minimum ? minimum.error() : maximum.error());
    }
    const double lower = minimum->balance.volumeCubicMeters;
    const double higher = maximum->balance.volumeCubicMeters;
    if (inventory.volumeCubicMeters <= lower && lower < higher && !tiedAtCut(transitions, minimumShares)) {
        return minimum;
    }
    if (inventory.volumeCubicMeters >= higher && lower < higher && !tiedAtCut(transitions, maximumShares)) {
        return maximum;
    }
    if (transitions.size() == 2 && lower < inventory.volumeCubicMeters && inventory.volumeCubicMeters < higher) {
        const double share = (inventory.volumeCubicMeters - lower) / (higher - lower);
        for (const auto& transition : transitions) {
            auto& current = minimumShares[transition.componentIndex];
            current = std::lerp(current, maximumShares[transition.componentIndex], share);
        }
        return applyShares(composition, std::move(trial), minimumShares);
    }
    // Preserve the residual direction away from the solution. Only the pressure solve may publish an ambiguity.
    auto& unresolved = inventory.volumeCubicMeters >= higher ? *maximum : *minimum;
    for (const auto& transition : transitions) {
        unresolved.ambiguousComponents.push_back(composition.constituents[transition.componentIndex].law->component);
    }
    return std::move(unresolved);
}
} // namespace derivean::simulation::thermodynamics::mixture
