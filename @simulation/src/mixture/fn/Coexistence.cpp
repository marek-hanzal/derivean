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
        const auto& [cold, hot, intermediateSolid] = trial.equilibria[index];
        if (intermediateSolid) {
            return solveSolidusIntersection(composition, inventory, pressurePascals, std::move(trial), upper, index);
        }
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
        const double share = required / (required + excess);
        const double lowerVolume = trial.balance.volumeCubicMeters;
        const double upperVolume = upper.volumeCubicMeters;
        // A two-state melt beside the intersection can meet the enthalpy
        // budget yet miss the tighter energy check on a repeated query.
        // For an increasing energy jump the two volume residuals have the
        // same sign (their ratio is the positive enthalpy/energy jump ratio).
        const double lowerEnergy = trial.balance.internalEnergyJoules;
        if (transitions.size() == 1 && lowerEnergy < upper.internalEnergyJoules &&
            lowerEnergy <= inventory.internalEnergyJoules &&
            inventory.internalEnergyJoules <= upper.internalEnergyJoules) {
            const auto index = transitions.front().componentIndex;
            const auto& endpoints = trial.equilibria[index];
            if (composition.constituents[index].law->solidusIntersectionPascals &&
                endpoints.lower.liquidMassFraction != endpoints.upper->liquidMassFraction) {
                const double energyShare =
                    (inventory.internalEnergyJoules - lowerEnergy) / (upper.internalEnergyJoules - lowerEnergy);
                return applyShares(composition, std::move(trial), std::vector<double>(count, energyShare));
            }
        }
        // Try the volume lever only when the inner enthalpy tolerance alone could
        // move the volume outside its budget. Still check both sums after interpolation.
        const double shareResolution = energyTolerance(trial.balance, inventory, pressurePascals) / (required + excess);
        if (transitions.size() == 1 &&
            std::abs(upperVolume - lowerVolume) * shareResolution > volumeTolerance(inventory) &&
            std::abs(std::lerp(lowerVolume, upperVolume, share) - inventory.volumeCubicMeters) >
                volumeTolerance(inventory)) {
            const double volumeShare = (inventory.volumeCubicMeters - lowerVolume) / (upperVolume - lowerVolume);
            if (volumeShare >= 0 && volumeShare <= 1 && std::abs(volumeShare - share) <= 2 * shareResolution) {
                auto candidate = applyShares(composition, trial, std::vector<double>(count, volumeShare));
                if (candidate && withinResidualBudgets(*candidate, inventory, pressurePascals)) {
                    return candidate;
                }
            }
        }
        return applyShares(composition, std::move(trial), std::vector<double>(count, share));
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
    // Preserve the residual direction outside the feasible interval. Inside, construct a
    // matching allocation even if more than two shares leave the split underdetermined.
    auto& candidate = inventory.volumeCubicMeters >= higher ? maximum : minimum;
    if (lower < inventory.volumeCubicMeters && inventory.volumeCubicMeters < higher) {
        const double share = (inventory.volumeCubicMeters - lower) / (higher - lower);
        for (const auto& transition : transitions) {
            auto& current = minimumShares[transition.componentIndex];
            current = std::lerp(current, maximumShares[transition.componentIndex], share);
        }
        candidate = applyShares(composition, std::move(trial), minimumShares);
        if (!candidate || transitions.size() == 2) {
            return std::move(candidate);
        }
    }
    for (const auto& transition : transitions) {
        candidate->ambiguousComponents.push_back(composition.constituents[transition.componentIndex].law->component);
    }
    std::ranges::sort(candidate->ambiguousComponents);
    return std::move(candidate);
}
} // namespace derivean::simulation::thermodynamics::mixture
