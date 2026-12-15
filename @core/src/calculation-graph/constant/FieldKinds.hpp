#pragma once

#include <cstdint>
#include <limits>

namespace derivean::core::graph {

inline constexpr auto noIndex = std::numeric_limits<std::uint32_t>::max();

enum class Origin : std::uint8_t { committed, intermediate, proposal, previous };
enum class Scope : std::uint8_t { point, volume, region, interval };

} // namespace derivean::core::graph
