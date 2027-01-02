#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "scratch-memory/fn/SoftwarePrefetch.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::sphericalMultigrid {

std::shared_ptr<const CompactScalarLaplacianGeometry> acquireCompactScalarLaplacianGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& grid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<CompactScalarLaplacianGeometry>(grid, [&]() {
        auto geometry = std::make_shared<CompactScalarLaplacianGeometry>();
        const std::uint32_t cellCount = grid.totalCellCount;
        geometry->cells.resize(cellCount);
        geometry->csrRowOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
        geometry->csrNeighborCells.reserve(static_cast<std::size_t>(cellCount) * 6U);
        geometry->csrNeighborConductances.reserve(static_cast<std::size_t>(cellCount) * 6U);
        const auto* edgesData = grid.edges.data();
        constexpr std::size_t edgeGatherPrefetchLookahead = 6U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            scratchMemory::prefetchIndexedRowLookaheadLowLocality(grid.cellIncidentEdgeIndices,
                                                                  grid.cellPolygonVertexCounts, cellIndex, cellCount,
                                                                  edgeGatherPrefetchLookahead, edgesData);
            auto& cell = geometry->cells[cellIndex];
            cell.cellAreaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            cell.neighborCount = neighborCount;
            geometry->csrRowOffsets[cellIndex] = geometry->csrNeighborCells.size();
            double diagonalSum = 0.0;
            for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                if (slot >= neighborCount) {
                    // Pad slot 5 on the 12 icosahedral pentagons to self with zero weight for branchless 6-slot SpMV.
                    cell.neighborCellIndices[slot] = cellIndex;
                    cell.geometricEdgeFactors[slot] = 0.0;
                    continue;
                }
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
                cell.neighborCellIndices[slot] = neighborIndex;
                cell.geometricEdgeFactors[slot] = geometricFactor;
                geometry->csrNeighborCells.push_back(neighborIndex);
                geometry->csrNeighborConductances.push_back(geometricFactor);
                diagonalSum += geometricFactor;
            }
            cell.geometricDiagonalSum = diagonalSum;
        }
        geometry->csrRowOffsets[cellCount] = geometry->csrNeighborCells.size();
        return geometry;
    });
}

} // namespace derivean::simulation::sphericalMultigrid
