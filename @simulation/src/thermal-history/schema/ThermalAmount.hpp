#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <compare>

namespace derivean::simulation::planet {

// Integrated stellar input exceeds the range of a single portion counter.
// Keep a floor in joules and a nonnegative remainder in internal energy units.
struct ThermalAmount {
    world::QuantityCount wholeJoules{};
    world::QuantityCount fractionalCounts{};
    auto operator<=>(const ThermalAmount&) const = default;
};

} // namespace derivean::simulation::planet
