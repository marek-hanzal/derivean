#include "mixture/fn/PressureTrial.hpp"
#include <format>
#include <numeric>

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
    const auto endpoints = equilibrium;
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
    const double minimumEnergy = std::min(trial.balance.internalEnergyJoules, intermediate->internalEnergyJoules);
    const double below = enthalpyResidual(trial.balance, inventory, pressurePascals);
    const double between = enthalpyResidual(*intermediate, inventory, pressurePascals);
    const double above = enthalpyResidual(upper, inventory, pressurePascals);
    if (!(below < between && between < above && std::isfinite(above - below))) {
        return failure(numericalFailure, "Unresolved solidus enthalpies in J");
    }
    // If only the energy section is available, start its search at the
    // melt vertex. Neither enthalpy lever can extrapolate past that vertex.
    const auto direct = above < 0 ? hot : combineEndpoints(cold, hot, -below / (above - below));
    const auto throughSolid = above < 0      ? hot
                              : between >= 0 ? combineEndpoints(cold, middle, -below / (between - below))
                                             : combineEndpoints(middle, hot, -between / (above - between));
    const auto directBalance = at(direct);
    const auto solidBalance = at(throughSolid);
    if (!directBalance || !solidBalance) {
        return std::unexpected(!directBalance ? directBalance.error() : solidBalance.error());
    }
    const double first = directBalance->volumeCubicMeters;
    const double second = solidBalance->volumeCubicMeters;
    // Rank belongs to the whole specific-volume/energy triangle. The two
    // extensive volumes in a section can round together near a vertex.
    const double solidVolumeChange = middle.solidVolumeCubicMetersPerKilogram - cold.solidVolumeCubicMetersPerKilogram;
    const double meltVolumeChange = hot.solidVolumeCubicMetersPerKilogram + hot.liquidVolumeCubicMetersPerKilogram -
                                    cold.solidVolumeCubicMetersPerKilogram;
    const double solidEnergyChange =
        middle.specificInternalEnergyJoulesPerKilogram - cold.specificInternalEnergyJoulesPerKilogram;
    const double meltEnergyChange =
        hot.specificInternalEnergyJoulesPerKilogram - cold.specificInternalEnergyJoulesPerKilogram;
    const double firstProduct = solidVolumeChange * meltEnergyChange;
    const double secondProduct = meltVolumeChange * solidEnergyChange;
    const double determinant = firstProduct - secondProduct;
    if (determinant == 0 && below != 0 && above != 0) {
        trial.ambiguousComponents.push_back(composition.constituents[componentIndex].law->component);
    }
    // Outside the section keep the physical endpoint and its signed pressure residual.
    const double target = inventory.volumeCubicMeters;
    const auto selected = target <= std::min(first, second) ? (first <= second ? direct : throughSolid)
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

    // Energy cannot select a solid when their specific energies coincide.
    // The Mg2SiO4 melt has higher internal energy than either solid, making
    // both energy limits monotone in the reported liquid mass.
    if (solidEnergyChange == 0 || !(meltEnergyChange > std::max(0., solidEnergyChange))) {
        return trial;
    }
    const double kilograms = composition.constituents[componentIndex].kilograms;
    const double energy = inventory.internalEnergyJoules;
    // Even a one-step miss of the energy interval rules out this pressure.
    // Keep the signed enthalpy-section residual for the pressure bracket.
    if (energy < minimumEnergy || energy > upper.internalEnergyJoules) {
        trial.outsideIntersectionEnergyRange = true;
        return trial;
    }
    if (energy == upper.internalEnergyJoules) {
        equilibrium = {hot};
        trial.balance = upper;
        return trial;
    }

    // Work in the quotient the caller can actually reconstruct. If a rounded
    // fraction puts the target just beyond an edge, find the closest fraction
    // on that edge's admissible side. Never widen the energy interval.
    double lower = 0.;
    double higher = hot.liquidMassFraction;
    // A small energy difference between the solids amplifies the last
    // rounding error of the enthalpy levers. Solve the same two linear
    // equations once for the remaining interior volume and energy errors.
    double initialFraction = selected.liquidMassFraction;
    if (std::min(first, second) < target && target < std::max(first, second) && determinant != 0) {
        const double meltCorrectionKilograms = (solidVolumeChange * (energy - balance->internalEnergyJoules) -
                                                solidEnergyChange * (target - balance->volumeCubicMeters)) /
                                               determinant;
        const double refined = initialFraction + hot.liquidMassFraction * (meltCorrectionKilograms / kilograms);
        if (refined >= lower && refined <= higher) {
            initialFraction = refined;
        }
    }
    double fraction = initialFraction;
    std::optional<ComponentEquilibrium> feasible;
    while (true) {
        const double reported = intersectionLiquidKilograms(kilograms, fraction) / kilograms;
        equilibrium = atIntersectionFraction(endpoints, reported);
        const auto firstLimit = sumContributions(composition, trial.equilibria);
        const auto secondLimit = sumContributions(composition, trial.equilibria, true);
        if (!firstLimit || !secondLimit) {
            return std::unexpected(!firstLimit ? firstLimit.error() : secondLimit.error());
        }
        const auto [minimum, maximum] =
            std::minmax(firstLimit->internalEnergyJoules, secondLimit->internalEnergyJoules);
        if (minimum < maximum && minimum <= energy && energy <= maximum) {
            feasible = equilibrium;
            if (fraction == initialFraction) {
                break;
            }
        }
        if (maximum < energy || (minimum < maximum && minimum <= energy && fraction < initialFraction)) {
            lower = fraction;
        } else {
            higher = fraction;
        }
        const double next = std::midpoint(lower, higher);
        if (next == lower || next == higher) {
            break;
        }
        fraction = next;
    }
    if (!feasible) {
        return failure(numericalFailure, "No representable liquid mass selects the requested energy");
    }
    // Use the very same energy split as a repeated forward query. A volume
    // miss is a pressure residual, never an accepted state.
    equilibrium = *feasible;
    const auto constrained = resolveEnergy(composition, trial.equilibria, energy);
    if (!constrained) {
        return std::unexpected(constrained.error());
    }
    trial.balance = *constrained;
    return trial;
}
} // namespace derivean::simulation::thermodynamics::mixture
