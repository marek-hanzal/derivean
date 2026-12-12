#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <span>

namespace derivean::world {

// Non-owning range into a confirmed snapshot. A virtual cut still reports the root's extent.
struct MaterialView {
    VolumeAddress owner{};
    MaterialState state = MaterialState::Unavailable;
    std::span<const MaterialPortion> portions;
    const MaterialBlock* block{};
    std::size_t first{};
    const MaterialInventory* inventory{};
};

} // namespace derivean::world
