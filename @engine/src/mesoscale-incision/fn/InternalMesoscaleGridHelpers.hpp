#pragma once

#include "arithmetic/fn/ExactSum.hpp"
#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision::detail {

[[nodiscard]] inline bool isPinnedOrOutletTileNode(const DifferentialIncisionTile& tile, std::uint32_t rowIndex,
                                                   std::uint32_t columnIndex, std::uint32_t nodeIndex) noexcept {
    if (rowIndex == 0U || columnIndex == 0U || rowIndex + 1U == tile.gridSide || columnIndex + 1U == tile.gridSide) {
        return true;
    }
    if (nodeIndex < tile.boundaryOutletMask.size() && tile.boundaryOutletMask[nodeIndex] != 0U) {
        return true;
    }
    return nodeIndex < tile.submergedMask.size() && tile.submergedMask[nodeIndex] != 0U;
}

template <typename NeighborVisitor>
inline void forEachCardinalGridNeighbor(std::uint32_t rowIndex, std::uint32_t columnIndex, std::uint32_t gridSide,
                                        NeighborVisitor&& visitor) noexcept {
    constexpr std::array<std::int32_t, 4U> rowOffsets{-1, 1, 0, 0};
    constexpr std::array<std::int32_t, 4U> columnOffsets{0, 0, -1, 1};
    const auto gridSideSigned = static_cast<std::int32_t>(gridSide);
    for (std::uint32_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
        const std::int32_t neighborRow = static_cast<std::int32_t>(rowIndex) + rowOffsets[directionIndex];
        const std::int32_t neighborColumn = static_cast<std::int32_t>(columnIndex) + columnOffsets[directionIndex];
        if (neighborRow >= 0 && neighborRow < gridSideSigned && neighborColumn >= 0 &&
            neighborColumn < gridSideSigned) {
            visitor(static_cast<std::uint32_t>(neighborRow) * gridSide + static_cast<std::uint32_t>(neighborColumn));
        }
    }
}

[[nodiscard]] inline double computeCompensatedExactSum(std::span<const double> values) noexcept {
    double runningSum = 0.0;
    double residualAccumulator = 0.0;
    for (const double value : values) {
        const auto [nextSum, roundingError] = derivean::core::exactSum(runningSum, value);
        runningSum = nextSum;
        residualAccumulator += roundingError;
    }
    return runningSum + residualAccumulator;
}

[[nodiscard]] inline bool isGridPerimeterNode(std::uint32_t rowIndex, std::uint32_t columnIndex,
                                              std::uint32_t gridSide) noexcept {
    return rowIndex == 0U || columnIndex == 0U || rowIndex + 1U == gridSide || columnIndex + 1U == gridSide;
}

} // namespace derivean::engine::mesoscaleIncision::detail
