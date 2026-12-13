#pragma once

#include "thermal-history/fn/ThermalAccounting.hpp"
#include "thermal-history/schema/ThermalBudget.hpp"
#include "world-balance/fn/Encoding.hpp"

#include <nlohmann/json.hpp>
#include <stdexcept>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeThermalBudget(const ThermalBudget& budget) {
    auto change = budget.absorbed;
    if (!subtractThermalAmount(change, budget.emitted) || !addThermalAmount(change, budget.radiogenic)) {
        throw std::overflow_error("Unrepresentable net heat over the simulation");
    }
    const auto exact = [](ThermalAmount amount) {
        return nlohmann::json{{"wholeJoules", world::encodeCount(amount.wholeJoules)},
                              {"fractionalCounts", static_cast<std::uint32_t>(amount.fractionalCounts)}};
    };
    return {{"absorbedSolarJoules", thermalJoules(budget.absorbed)},
            {"emittedJoules", thermalJoules(budget.emitted)},
            {"radiogenicJoules", thermalJoules(budget.radiogenic)},
            {"netInputJoules", thermalJoules(change)},
            {"exact",
             {{"fractionBits", world::internalEnergyFractionBits},
              {"absorbedSolar", exact(budget.absorbed)},
              {"emitted", exact(budget.emitted)},
              {"radiogenic", exact(budget.radiogenic)},
              {"netInput", exact(change)}}}};
}

} // namespace derivean::simulation::planet
