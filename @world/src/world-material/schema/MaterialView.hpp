#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <span>

namespace derivean::world {

// The inventory owns the catalog and memory-only planes. Cache reads must also pin
// their plane for the lifetime of the view. Structural edits invalidate private ranges.
struct MaterialView {
    VolumeAddress owner{};
    MaterialState state = MaterialState::Unavailable;
    std::span<const MaterialPortion> portions;
    const MaterialBlock* block{};
    std::shared_ptr<const MaterialBlock> pinned{};
    std::size_t first{};
    const MaterialInventory* inventory{};
};

} // namespace derivean::world
