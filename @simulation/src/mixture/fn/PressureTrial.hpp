#pragma once
#include "mixture/fn/ComponentStates.hpp"
#include "mixture/schema/Inventory.hpp"
#include "mixture/schema/PressureTrial.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermodynamics::mixture {
[[nodiscard]] inline double enthalpyResidual(const Balance& balance, Inventory inventory, double pressurePascals) {
    return std::fma(pressurePascals, balance.volumeCubicMeters - inventory.volumeCubicMeters,
                    balance.internalEnergyJoules - inventory.internalEnergyJoules);
}

[[nodiscard]] inline double volumeTolerance(Inventory inventory) {
    return 32 * std::numeric_limits<double>::epsilon() * inventory.volumeCubicMeters;
}

[[nodiscard]] inline double energyTolerance(const Balance& balance, Inventory inventory, double pressurePascals) {
    return 128 * std::numeric_limits<double>::epsilon() *
           std::max({std::abs(inventory.internalEnergyJoules), balance.absoluteContributionsJoules,
                     pressurePascals * inventory.volumeCubicMeters});
}

[[nodiscard]] inline bool withinResidualBudgets(const PressureTrial& trial, Inventory inventory,
                                                double pressurePascals) {
    const double volumeError = std::abs(trial.balance.volumeCubicMeters - inventory.volumeCubicMeters);
    // At adjacent temperatures the closest enthalpy may be many ulps of a nearly zero U.
    // Convert its local bound back to U using the actual volume residual.
    const double resolution = trial.adjacentEnthalpyResolutionJoules + pressurePascals * volumeError;
    return volumeError <= volumeTolerance(inventory) &&
           std::abs(trial.balance.internalEnergyJoules - inventory.internalEnergyJoules) <=
               std::max(resolution, 2 * energyTolerance(trial.balance, inventory, pressurePascals));
}

[[nodiscard]] Result<PressureTrial> solveIsobar(const Composition& composition, Inventory inventory,
                                                double pressurePascals);
[[nodiscard]] Result<PressureTrial> solveSolidusIntersection(const Composition& composition, Inventory inventory,
                                                             double pressurePascals, PressureTrial trial,
                                                             const Balance& upper, std::size_t componentIndex);
[[nodiscard]] Result<PressureTrial> solveCoexistence(const Composition& composition, Inventory inventory,
                                                     double pressurePascals, PressureTrial trial, const Balance& upper);
} // namespace derivean::simulation::thermodynamics::mixture
