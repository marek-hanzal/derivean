#pragma once

#include "planet-columns/fn/VoronoiGridGeometryCache.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

struct CoarseNeighborConductance {
    std::uint32_t neighborCell = 0U;
    double unitConductance = 0.0;
};

struct SortedCoarseScalarLaplacianTopology {
    std::uint32_t cellCount = 0U;
    std::vector<std::size_t> rowOffsets;
    std::vector<std::size_t> lowerTriangleEnds;
    std::vector<std::uint32_t> neighborCells;
    std::vector<double> unitConductances;
};

// Builds and caches the sorted CSR adjacency and unit geometric conductances (edgeLength / centerDistance) for a
// coarse VoronoiSphereGrid so repeated multigrid hierarchy updates reuse the immutable topology without re-sorting.
[[nodiscard]] inline std::shared_ptr<const SortedCoarseScalarLaplacianTopology>
acquireSortedCoarseScalarLaplacianTopology(const world::voronoiSphere::VoronoiSphereGrid& coarseGrid) {
    return planetColumns::acquireCachedVoronoiGridGeometry<SortedCoarseScalarLaplacianTopology>(coarseGrid, [&]() {
        auto topology = std::make_shared<SortedCoarseScalarLaplacianTopology>();
        const std::uint32_t coarseCells = coarseGrid.totalCellCount;
        topology->cellCount = coarseCells;
        topology->rowOffsets.resize(static_cast<std::size_t>(coarseCells) + 1U, 0U);
        topology->lowerTriangleEnds.resize(coarseCells, 0U);
        topology->neighborCells.reserve(static_cast<std::size_t>(coarseCells) * 6U);
        topology->unitConductances.reserve(static_cast<std::size_t>(coarseCells) * 6U);

        std::vector<CoarseNeighborConductance> rowBuffer;
        rowBuffer.reserve(8U);
        for (std::uint32_t row = 0U; row < coarseCells; ++row) {
            rowBuffer.clear();
            const std::uint8_t neighborCount = coarseGrid.cellPolygonVertexCounts[row];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const auto& edge = coarseGrid.edges[coarseGrid.cellIncidentEdgeIndices[row][slot]];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == row) ? edge.secondCellIndex : edge.firstCellIndex;
                const double unitConductance = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0e-12);
                rowBuffer.push_back(
                    CoarseNeighborConductance{.neighborCell = neighborIndex, .unitConductance = unitConductance});
            }
            std::ranges::sort(rowBuffer, {}, &CoarseNeighborConductance::neighborCell);
            const std::size_t rowBegin = topology->neighborCells.size();
            topology->rowOffsets[row] = rowBegin;
            std::size_t lowerEnd = rowBegin;
            for (const auto& entry : rowBuffer) {
                topology->neighborCells.push_back(entry.neighborCell);
                topology->unitConductances.push_back(entry.unitConductance);
                if (entry.neighborCell < row) {
                    ++lowerEnd;
                }
            }
            topology->lowerTriangleEnds[row] = lowerEnd;
        }
        topology->rowOffsets[coarseCells] = topology->neighborCells.size();
        return topology;
    });
}

} // namespace derivean::simulation::sphericalMultigrid::detail
