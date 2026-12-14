#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-refinement/schema/MatterChildPoints.hpp"
#include <cstdint>

namespace derivean::world {
struct MatterPartitionChange {
    std::uint32_t ancestorPoint;
    MatterChildPoints childPoints;
    // Closed footprint. Dependencies touching its boundary may also need recalculation.
    SpaceBox region;
};
} // namespace derivean::world
