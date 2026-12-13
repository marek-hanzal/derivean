#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::simulation::planet {

// Collect gross demands in kilograms, then replace each by its admission
// fraction. Both kinds of transfer spend the same integer budget.
struct MantleDonor {
    double circulation{};
    double exchange{};
    world::QuantityCount remainingMassCounts{};
};

} // namespace derivean::simulation::planet
