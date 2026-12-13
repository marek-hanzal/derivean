#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

namespace derivean::world {

struct MagmaAmount {
    // Same exact units as MaterialBalance. No bulk momentum in the overdamped transport.
    QuantityCount mass{};
    QuantityCount internalEnergy{};
    bool operator==(const MagmaAmount&) const = default;
};

} // namespace derivean::world
