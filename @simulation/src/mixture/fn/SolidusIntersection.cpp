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
    equilibrium = {middle};
    const auto intermediate = sumContributions(composition, trial.equilibria);
    if (!intermediate) {
        return std::unexpected(intermediate.error());
    }
    const double below = enthalpyResidual(trial.balance, inventory, pressurePascals);
    const double between = enthalpyResidual(*intermediate, inventory, pressurePascals);
    const double above = enthalpyResidual(upper, inventory, pressurePascals);
    if (!(below < between && between < above && std::isfinite(above - below))) {
        return failure(numericalFailure, "Unresolved solidus enthalpies in J");
    }
    const auto direct = combineEndpoints(cold, hot, -below / (above - below));
    const auto throughSolid = between >= 0 ? combineEndpoints(cold, middle, -below / (between - below))
                                           : combineEndpoints(middle, hot, -between / (above - between));
    const auto volume = [&](const PhaseProperties& endpoint) -> Result<double> {
        equilibrium.lower = endpoint;
        const auto balance = sumContributions(composition, trial.equilibria);
        if (!balance) {
            return std::unexpected(balance.error());
        }
        return balance->volumeCubicMeters;
    };
    const auto first = volume(direct);
    const auto second = volume(throughSolid);
    if (!first || !second) {
        return std::unexpected(!first ? first.error() : second.error());
    }
    if (*first == *second && below != 0 && above != 0) {
        trial.ambiguousComponents.push_back(composition.constituents[componentIndex].law->component);
    }
    // Outside the section keep the physical endpoint and its signed pressure residual.
    const double target = inventory.volumeCubicMeters;
    if (target <= std::min(*first, *second)) {
        equilibrium.lower = *first <= *second ? direct : throughSolid;
    } else if (target >= std::max(*first, *second)) {
        equilibrium.lower = *first >= *second ? direct : throughSolid;
    } else {
        equilibrium.lower = combineEndpoints(direct, throughSolid, (target - *first) / (*second - *first));
    }
    const auto balance = sumContributions(composition, trial.equilibria);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    trial.balance = *balance;
    return trial;
}
} // namespace derivean::simulation::thermodynamics::mixture
