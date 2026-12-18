#pragma once

#include "crustal-impacts/schema/ImpactFootprintScratch.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {

inline void collectImpactFootprintCells(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                        const core::Vector3Double& centerDirection, std::uint32_t hostCellIndex,
                                        double searchRadiusMeters, double planetRadiusMeters,
                                        ImpactFootprintScratch& scratch, std::vector<std::uint32_t>& cellsOut) {
    cellsOut.clear();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hostCellIndex >= cellCount) {
        return;
    }
    const double searchArcRadians = std::min(searchRadiusMeters / std::max(planetRadiusMeters, 1.0), std::numbers::pi);
    const double minimumCosine = std::cos(searchArcRadians);

    const std::uint32_t activeGeneration = scratch.beginVisitedGeneration(cellCount);
    scratch.visitedGenerationByCell[hostCellIndex] = activeGeneration;
    cellsOut.push_back(hostCellIndex);
    for (std::size_t cursor = 0U; cursor < cellsOut.size(); ++cursor) {
        const std::uint32_t cellIndex = cellsOut[cursor];
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cellIndex][slot];
            if (neighbor >= cellCount || scratch.visitedGenerationByCell[neighbor] == activeGeneration) {
                continue;
            }
            if (core::computeDotProduct(surfaceGrid.cellDirections[neighbor], centerDirection) >= minimumCosine) {
                scratch.visitedGenerationByCell[neighbor] = activeGeneration;
                cellsOut.push_back(neighbor);
            }
        }
    }
    std::ranges::sort(cellsOut);
}

} // namespace derivean::simulation::crustalImpacts
