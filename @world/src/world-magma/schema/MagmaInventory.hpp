#pragma once

#include "world-lava/schema/LavaDeposit.hpp"
#include "world-magma/schema/MagmaAmount.hpp"
#include "world-magma/schema/MagmaBudget.hpp"
#include "world-magma/schema/MagmaOutlet.hpp"

#include <vector>

namespace derivean::world {

struct MagmaInventory {
    // Empty before first extraction, otherwise one cumulative account per radial source.
    std::vector<MagmaBudget> byCell{};
    std::vector<MagmaOutlet> outlets{};
    // At most one deposit per material marker, in strictly increasing marker order.
    std::vector<LavaDeposit> lava{};
    // Delivered counts returned to the host without a surviving tag. An
    // outlet can transfer heat alone while retaining its entire liquid mass.
    MagmaAmount assimilated{};
    bool operator==(const MagmaInventory&) const = default;
};

} // namespace derivean::world
