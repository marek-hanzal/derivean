#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::render::world {

struct LavaColumn {
    ::derivean::world::QuantityCount depositedMass{};
    ::derivean::world::QuantityCount intervalMass{};
    std::uint64_t pulses{};
    std::optional<std::size_t> largestPulseIndex{};
};

} // namespace derivean::render::world
