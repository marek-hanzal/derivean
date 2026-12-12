#pragma once

#include "world-volume/schema/VolumeAddress.hpp"

#include <cstddef>

namespace derivean::world {

// A range is immutable after assignment. Its local ordinal identifies the same composition
// and origin throughout this inventory, independently of other ranges or palette growth.
struct PortionAddress {
    VolumeAddress volume;
    std::size_t ordinal{};
    auto operator<=>(const PortionAddress&) const = default;
};

} // namespace derivean::world
