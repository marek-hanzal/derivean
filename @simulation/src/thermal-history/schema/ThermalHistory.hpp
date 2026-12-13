#pragma once

#include "thermal-history/schema/ThermalBudget.hpp"
#include "time/schema/SimulationClock.hpp"

#include <vector>

namespace derivean::simulation::planet {

struct ThermalHistory {
    ThermalBudget budget{};
    // Only the unfinished interval needs a continuation. Subtract the signed
    // change from each committed silicate stock to evaluate from the same
    // left endpoint, independent of how often the player stopped the clock.
    time::SimulationClock anchor{};
    ThermalBudget anchorBudget{};
    std::vector<world::QuantityCount> appliedEnergyCounts{};
    // Two complete planes in silicate stock order, basal then surface.
    // The closed interval stores the same planes as absolute opening counts.
    std::vector<world::QuantityCount> appliedSurfaceMassCounts{};
};

} // namespace derivean::simulation::planet
