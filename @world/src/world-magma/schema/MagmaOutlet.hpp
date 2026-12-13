#pragma once

#include "world-magma/schema/MagmaAmount.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world {

struct MagmaOutlet {
    // Part of the upper stock at the lip, not an additional material owner.
    std::uint32_t cellIndex{};
    std::uint32_t markerIndex{};
    Vector3Double direction{};
    double heightMeters{};
    double widthMeters{};
    MagmaAmount liquid{};
    bool operator==(const MagmaOutlet&) const = default;
};

} // namespace derivean::world
