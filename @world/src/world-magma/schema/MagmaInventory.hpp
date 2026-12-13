#pragma once

#include "world-magma/schema/MagmaBudget.hpp"
#include "world-magma/schema/MagmaOutlet.hpp"

#include <vector>

namespace derivean::world {

struct MagmaInventory {
    // Empty before first extraction, otherwise one cumulative account per radial source.
    std::vector<MagmaBudget> byCell{};
    std::vector<MagmaOutlet> outlets{};
    bool operator==(const MagmaInventory&) const = default;
};

} // namespace derivean::world
