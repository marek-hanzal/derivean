#include "sphere/construction/fn/OrderVoronoiCellsSpatially.hpp"

#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>

namespace derivean::simulation::sphere {

namespace {

inline std::uint32_t expandBits10To30(std::uint32_t value) noexcept {
    value = (value | (value << 16U)) & 0x030000FFU;
    value = (value | (value << 8U)) & 0x0300F00FU;
    value = (value | (value << 4U)) & 0x030C30C3U;
    value = (value | (value << 2U)) & 0x09249249U;
    return value;
}

inline std::uint32_t computeUnitDirectionMortonCode(const math::Vector3Double& unitDirection) noexcept {
    const auto quantizeCoordinate = [](double coordinate) noexcept -> std::uint32_t {
        const double normalized = std::clamp((coordinate + 1.0) * 0.5, 0.0, 1.0);
        return static_cast<std::uint32_t>(normalized * 1023.0);
    };
    const std::uint32_t quantizedX = quantizeCoordinate(unitDirection.coordinateX);
    const std::uint32_t quantizedY = quantizeCoordinate(unitDirection.coordinateY);
    const std::uint32_t quantizedZ = quantizeCoordinate(unitDirection.coordinateZ);
    return (expandBits10To30(quantizedX) << 2U) | (expandBits10To30(quantizedY) << 1U) | expandBits10To30(quantizedZ);
}

} // namespace

void orderVoronoiCellsSpatially(VoronoiSphereGrid& grid,
                                std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles) {
    // Spatial Morton Z-order permutation of cells improves L1/L2 cache locality in edge-based finite-volume loops.
    std::vector<std::uint32_t> sortedOldCellOrder(grid.totalCellCount);
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        sortedOldCellOrder[cellIndex] = cellIndex;
    }
    std::sort(sortedOldCellOrder.begin(), sortedOldCellOrder.end(),
              [&](std::uint32_t firstOldIndex, std::uint32_t secondOldIndex) {
                  const std::uint32_t firstCode = computeUnitDirectionMortonCode(grid.cellDirections[firstOldIndex]);
                  const std::uint32_t secondCode = computeUnitDirectionMortonCode(grid.cellDirections[secondOldIndex]);
                  return firstCode != secondCode ? (firstCode < secondCode) : (firstOldIndex < secondOldIndex);
              });

    std::vector<std::uint32_t> oldToNewCellIndex(grid.totalCellCount);
    std::vector<math::Vector3Double> reorderedDirections(grid.totalCellCount);
    std::vector<std::uint8_t> reorderedPolygonCounts(grid.totalCellCount);
    std::vector<std::array<std::uint32_t, 6>> reorderedIncidentTriangles(grid.totalCellCount);
    for (std::uint32_t newCellIndex = 0; newCellIndex < grid.totalCellCount; ++newCellIndex) {
        const std::uint32_t oldCellIndex = sortedOldCellOrder[newCellIndex];
        oldToNewCellIndex[oldCellIndex] = newCellIndex;
        reorderedDirections[newCellIndex] = grid.cellDirections[oldCellIndex];
        reorderedPolygonCounts[newCellIndex] = grid.cellPolygonVertexCounts[oldCellIndex];
        reorderedIncidentTriangles[newCellIndex] = orderedIncidentTriangles[oldCellIndex];
    }
    grid.cellDirections.swap(reorderedDirections);
    grid.cellPolygonVertexCounts.swap(reorderedPolygonCounts);
    orderedIncidentTriangles.swap(reorderedIncidentTriangles);
    for (DelaunayTriangle& triangle : grid.triangles) {
        for (std::uint32_t cornerSlot = 0; cornerSlot < 3U; ++cornerSlot) {
            triangle.vertexIndices[cornerSlot] = oldToNewCellIndex[triangle.vertexIndices[cornerSlot]];
        }
    }
}

} // namespace derivean::simulation::sphere
