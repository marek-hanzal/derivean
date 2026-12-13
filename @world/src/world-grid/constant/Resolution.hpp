#pragma once

#include <cstdint>
#include <limits>

namespace derivean::world {

// More than enough for 0.125 m voxels. Leave guard digits for metric differences.
inline constexpr unsigned maximumRefinements = 24;

inline constexpr std::uint32_t planetPanelWidth = 42;
static_assert(planetPanelWidth > 0 &&
              planetPanelWidth <= std::numeric_limits<std::uint32_t>::max() / 6 / planetPanelWidth);
inline constexpr std::uint32_t centerBlock = 6;

[[nodiscard]] constexpr std::uint32_t surfaceCellCount(std::uint32_t panelWidth) noexcept {
    return 6 * panelWidth * panelWidth;
}

inline constexpr auto planetSurfaceCellCount = surfaceCellCount(planetPanelWidth);

} // namespace derivean::world
