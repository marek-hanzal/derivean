#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include "world-volume/schema/VolumeAddress.hpp"

#include <cstddef>

namespace derivean::world {

struct MaterialPortion {
    MaterialBalance balance;
    std::size_t composition{};
    std::size_t originEvent{};
    VolumeAddress origin{};
    std::uint64_t identifier{};
};

} // namespace derivean::world
