#pragma once

#include <cstdint>
#include <optional>

namespace derivean::world {

// More than enough for 0.125 m voxels from the 21-wide panels. Leave guard digits for metric differences.
inline constexpr unsigned maximumRefinements = 24;

inline constexpr std::uint32_t standardPanelWidth = 21;
inline constexpr std::uint32_t detailedPanelWidth = 2 * standardPanelWidth;
inline constexpr std::uint32_t centerBlock = 6;

[[nodiscard]] constexpr std::uint32_t surfaceCellCount(std::uint32_t panelWidth) noexcept {
    return 6 * panelWidth * panelWidth;
}

[[nodiscard]] constexpr std::optional<std::uint32_t> panelWidthForCellCount(std::uint64_t count) noexcept {
    if (count == surfaceCellCount(standardPanelWidth)) {
        return standardPanelWidth;
    }
    if (count == surfaceCellCount(detailedPanelWidth)) {
        return detailedPanelWidth;
    }
    return {};
}

} // namespace derivean::world
