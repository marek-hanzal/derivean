#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>

namespace derivean::world {

// A coherent subset of the host's outer silicate stock. The source identifies
// the last crossing into this column. The host still owns all mass and heat.
struct Underthrust {
    std::uint32_t hostCellIndex{};
    unsigned hostSide{};
    std::uint32_t sourceCellIndex{};
    QuantityCount massCounts{};
    double footprintSquareMeters{};
    // Down on the entering plate, up on the host. Integrated across this contact.
    double normalForceNewtons{};

    bool operator==(const Underthrust&) const = default;
};

} // namespace derivean::world
