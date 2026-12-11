#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>

namespace derivean::render::world {

[[nodiscard]] inline std::uint64_t makeOrderedCellPairKey(std::uint32_t firstCell, std::uint32_t secondCell) noexcept {
    const std::uint32_t lowerCell = std::min(firstCell, secondCell);
    const std::uint32_t upperCell = std::max(firstCell, secondCell);
    return (static_cast<std::uint64_t>(lowerCell) << 32U) | static_cast<std::uint64_t>(upperCell);
}

[[nodiscard]] inline std::unordered_map<std::uint64_t, std::size_t> buildSourceEdgeIndexByCellPair(
    const simulation::sphere::VoronoiSphereGrid& sourceGrid) {
    std::unordered_map<std::uint64_t, std::size_t> sourceEdgeIndexByCellPair;
    sourceEdgeIndexByCellPair.reserve(sourceGrid.edges.size());
    for (std::size_t sourceEdgeIndex = 0U; sourceEdgeIndex < sourceGrid.edges.size(); ++sourceEdgeIndex) {
        const auto& sourceEdge = sourceGrid.edges[sourceEdgeIndex];
        sourceEdgeIndexByCellPair.emplace(makeOrderedCellPairKey(sourceEdge.firstCellIndex, sourceEdge.secondCellIndex),
                                          sourceEdgeIndex);
    }
    return sourceEdgeIndexByCellPair;
}

} // namespace derivean::render::world
