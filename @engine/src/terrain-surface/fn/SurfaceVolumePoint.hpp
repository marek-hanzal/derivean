#pragma once
#include "terrain-detail/constant/CoverageBudget.hpp"
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::engine::terrainDetail {
static_assert(maximumSourcePoints <= std::numeric_limits<std::uint16_t>::max());

[[nodiscard]] constexpr std::uint16_t surfaceVolumePointPlusOne(std::optional<std::uint32_t> point) {
    return point && *point < maximumSourcePoints ? static_cast<std::uint16_t>(*point + 1) : 0;
}
} // namespace derivean::engine::terrainDetail
