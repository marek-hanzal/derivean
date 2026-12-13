#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// Private to a single transport proposal. The two indices point into the opening stocks.
struct HeatAllowance {
    double specificJoulesPerKilogram{};
    std::uint32_t minimumStock{};
    std::uint32_t maximumStock{};
    world::QuantityCount retainedMass{};
    world::QuantityCount availableEnergy{};
    double inflowExcessJoules{};
    double inflowDeficitJoules{};
    world::QuantityCount increaseCapacity{};
    world::QuantityCount decreaseCapacity{};
    double increaseJoules{};
    double decreaseJoules{};
    double extraWithdrawalJoules{};
    double increaseFraction{};
    double decreaseFraction{};
    double withdrawalFraction{};
};

} // namespace derivean::simulation::planet
