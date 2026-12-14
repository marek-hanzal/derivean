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

[[nodiscard]] inline double energyTolerance(const Balance& balance, Inventory inventory, double pressurePascals) {
    return 128 * std::numeric_limits<double>::epsilon() *
           std::max({std::abs(inventory.internalEnergyJoules), balance.absoluteContributionsJoules,
                     pressurePascals * inventory.volumeCubicMeters});
}

[[nodiscard]] Result<PressureTrial> solveIsobar(const Composition& composition, Inventory inventory,
                                                double pressurePascals);
[[nodiscard]] Result<PressureTrial> solveCoexistence(const Composition& composition, Inventory inventory,
                                                     double pressurePascals, PressureTrial trial, const Balance& upper);
} // namespace derivean::simulation::thermodynamics::mixture
