#pragma once

#include <array>
#include <compare>
#include <cstdint>

namespace derivean::world {

// The root identifies a base volume. Dyadic indices are relative to that root, independent of cut order.
struct VolumeAddress {
    std::uint32_t block{};
    std::array<std::uint32_t, 3> root{};
    std::array<std::uint32_t, 3> offset{};
    unsigned horizontalLevel{};
    unsigned depthLevel{};
    auto operator<=>(const VolumeAddress&) const = default;
};

} // namespace derivean::world
