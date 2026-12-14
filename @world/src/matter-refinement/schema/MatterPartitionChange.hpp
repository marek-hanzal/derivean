#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include <array>
#include <cstdint>

namespace derivean::world {
struct MatterPartitionChange {
    std::uint32_t ancestorPoint;
    std::array<std::uint32_t, 2> childPoints;
    // Closed footprint. Dependencies touching its boundary may also need recalculation.
    SpaceBox region;
};
} // namespace derivean::world
