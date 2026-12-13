#pragma once

#include "world-lava/schema/LavaDeposit.hpp"
#include "world-magma/schema/MagmaBudget.hpp"
#include "world-magma/schema/MagmaOutlet.hpp"

#include <vector>

namespace derivean::world {

struct MagmaInventory {
    // Empty before first extraction, otherwise one cumulative account per radial source.
    std::vector<MagmaBudget> byCell{};
    std::vector<MagmaOutlet> outlets{};
    std::vector<LavaDeposit> lava{};
    bool operator==(const MagmaInventory&) const = default;
};

} // namespace derivean::world
