#pragma once
#include <array>
#include <compare>
#include <cstdint>

namespace derivean::world {
struct SpatialEntry {
    std::array<std::int32_t, 3> cell;
    std::uint32_t point;
    auto operator<=>(const SpatialEntry&) const = default;
};
} // namespace derivean::world
