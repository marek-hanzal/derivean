#pragma once

#include "world-balance/schema/PartIdentity.hpp"
#include "world-volume/schema/VolumeAddress.hpp"
#include <cstddef>
#include <variant>

namespace derivean::world {

// A material part's key is persistent across poses. A root owns stationary stock only.

using MaterialOwner = std::variant<VolumeAddress, PartIdentity>;

struct PortionAddress {
    MaterialOwner owner;
    std::size_t ordinal{};
    auto operator<=>(const PortionAddress&) const = default;
};

} // namespace derivean::world
