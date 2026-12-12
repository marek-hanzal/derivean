#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

namespace derivean::world {

// Exact intersection in donor coordinates, in units of 2^-maximumRefinements
// of one root. Cuts normal to the face never change its identity.
struct DirectedFace {
    std::uint64_t source{};
    std::uint64_t recipient{};
    VolumeAddress root;
    unsigned side{};
    std::array<std::uint32_t, 2> lower{};
    std::array<std::uint32_t, 2> upper{};
    auto operator<=>(const DirectedFace&) const = default;
};

} // namespace derivean::world
