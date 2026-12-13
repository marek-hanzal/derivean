#pragma once

#include "world-layout/schema/MaterialRegion.hpp"

namespace derivean::world {

// A projection only. A mixture occupies its volume once.
struct MaterialShare {
    MaterialRegion region;
    double volumeCubicMeters{};
    double massKilograms{};
    double internalEnergyJoules{};
};

} // namespace derivean::world
