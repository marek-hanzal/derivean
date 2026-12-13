#pragma once

#include "world-magma/schema/MagmaAmount.hpp"

namespace derivean::world {

struct MagmaBudget {
    // Gross throughput. The difference is the intrusion and all heat left in the host.
    MagmaAmount extracted{};
    MagmaAmount delivered{};
    bool operator==(const MagmaBudget&) const = default;
};

} // namespace derivean::world
