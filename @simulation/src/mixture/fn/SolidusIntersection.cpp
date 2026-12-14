#include "mixture/fn/PressureTrial.hpp"
#include <format>

namespace derivean::simulation::thermodynamics::mixture {
// At fixed enthalpy the three-state triangle cuts down to a line. Its ends are
// on the cold-to-hot edge and one of the two edges through the intermediate solid.
Result<PressureTrial> solveSolidusIntersection(const Composition& composition, Inventory inventory,
                                               double pressurePascals, PressureTrial trial, const Balance& upper,
                                               std::size_t componentIndex) {
    using enum ThermodynamicFailure;
    auto& equilibrium = trial.equilibria[componentIndex];
    const auto failure = [&](ThermodynamicFailure kind, const char* reason) {
        return std::unexpected(
            ThermodynamicError{kind,
                               std::format("{} at {} Pa and {} K", reason, pressurePascals, trial.temperatureKelvin),
                               {composition.constituents[componentIndex].law->component}});
    };
    if (std::ranges::count_if(trial.equilibria, [](const auto& state) {
            return state.upper.has_value();
        }) != 1) {
        return failure(unsupportedState, "Simultaneous free split at a solidus intersection");
    }
    const auto cold = equilibrium.lower;
    const auto middle = *equilibrium.intermediateSolid;
    const auto hot = *equilibrium.upper;
    const auto at = [&](const PhaseProperties& phase) {
        equilibrium = {phase};
        return sumContributions(composition, trial.equilibria);
    };
    const auto intermediate = at(middle);
    if (!intermediate) {
        return std::unexpected(intermediate.error());
    }
    const double coldJoules = trial.balance.internalEnergyJoules;
    const double below = enthalpyResidual(trial.balance, inventory, pressurePascals);
    const double between = enthalpyResidual(*intermediate, inventory, pressurePascals);
    const double above = enthalpyResidual(upper, inventory, pressurePascals);
    if (!(below < between && between < above && std::isfinite(above - below))) {
        return failure(numericalFailure, "Unresolved solidus enthalpies in J");
    }
    const auto direct = combineEndpoints(cold, hot, -below / (above - below));
    const auto throughSolid = between >= 0 ? combineEndpoints(cold, middle, -below / (between - below))
                                           : combineEndpoints(middle, hot, -between / (above - between));
    const auto directBalance = at(direct);
    const auto solidBalance = at(throughSolid);
    if (!directBalance || !solidBalance) {
        return std::unexpected(!directBalance ? directBalance.error() : solidBalance.error());
    }
    const double first = directBalance->volumeCubicMeters;
    const double second = solidBalance->volumeCubicMeters;
    if (first == second && below != 0 && above != 0) {
        trial.ambiguousComponents.push_back(composition.constituents[componentIndex].law->component);
    }
    // Outside the section keep the physical endpoint and its signed pressure residual.
    const double target = inventory.volumeCubicMeters;
    auto selected = target <= std::min(first, second) ? (first <= second ? direct : throughSolid)
                    : target >= std::max(first, second)
                        ? (first >= second ? direct : throughSolid)
                        : combineEndpoints(direct, throughSolid, (target - first) / (second - first));
    const auto balance = at(selected);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    trial.balance = *balance;
    if (!withinResidualBudgets(trial, inventory, pressurePascals) || !trial.ambiguousComponents.empty()) {
        return trial;
    }

    // At an edge, rounding in the enthalpy section can put the liquid fraction outside the
    // strict forward energy interval. Solve that same edge directly in joules if needed.
    const double share = selected.liquidMassFraction / hot.liquidMassFraction;
    const auto firstEdge = at(combineEndpoints(cold, hot, share));
    const auto secondEdge = at(combineEndpoints(middle, hot, share));
    if (!firstEdge || !secondEdge) {
        return std::unexpected(!firstEdge ? firstEdge.error() : secondEdge.error());
    }
    const double firstJoules = firstEdge->internalEnergyJoules;
    const double secondJoules = secondEdge->internalEnergyJoules;
    const double energy = inventory.internalEnergyJoules;
    if (energy < std::min(firstJoules, secondJoules) || energy > std::max(firstJoules, secondJoules)) {
        const bool firstCloser = std::abs(firstJoules - energy) < std::abs(secondJoules - energy);
        const double start = firstCloser ? coldJoules : intermediate->internalEnergyJoules;
        const double end = upper.internalEnergyJoules;
        if (start != end && energy >= std::min(start, end) && energy <= std::max(start, end)) {
            selected = combineEndpoints(firstCloser ? cold : middle, hot, (energy - start) / (end - start));
            const auto resolved = at(selected);
            if (!resolved) {
                return std::unexpected(resolved.error());
            }
            trial.balance = *resolved;
        }
    }
    equilibrium.lower = selected;
    return trial;
}
} // namespace derivean::simulation::thermodynamics::mixture
