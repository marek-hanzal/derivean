#pragma once

#include "lava-map/schema/LavaColumn.hpp"

#include <vector>

namespace derivean::render::world {

// Derived from a single confirmed inventory and the matching final marker positions.
// The interval is a subset of the inventory, never an additional deposit.
struct LavaMap {
    std::vector<LavaColumn> columns;
    std::vector<std::uint32_t> markerCells;
    ::derivean::world::QuantityCount peakMass{};
};

} // namespace derivean::render::world
