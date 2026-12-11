#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::test {

inline double computeWrittenMantleDiffusionResidual(const sphere::VoronoiSphereGrid& grid,
                                                    const secularThermal::MantleConvectionWorkspace& workspace,
                                                    std::span<const double> edgeLengths, std::span<const double> masses,
                                                    std::span<const double> initialColumns,
                                                    std::span<const double> finalColumns,
                                                    std::span<const std::uint32_t> subsetCells = {}) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const bool hasMasses = !masses.empty();
    std::vector<double> residualVector(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        residualVector[cellIndex] =
            grid.cellAreasSquareMeters[cellIndex] * (finalColumns[cellIndex] - initialColumns[cellIndex]);
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        const double firstMass = hasMasses ? masses[edge.firstCellIndex] : 1.0;
        const double secondMass = hasMasses ? masses[edge.secondCellIndex] : 1.0;
        const double flux =
            edgeLengths[edgeIndex] * 0.5 * (firstMass + secondMass) * edge.edgeGeometryRatio *
            (finalColumns[edge.firstCellIndex] / firstMass - finalColumns[edge.secondCellIndex] / secondMass);
        residualVector[edge.firstCellIndex] += flux;
        residualVector[edge.secondCellIndex] -= flux;
    }
    const bool useSubset = !subsetCells.empty();
    const std::size_t entryCount = useSubset ? subsetCells.size() : cellCount;
    double quantitySum = 0.0;
    double massAreaSum = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = useSubset ? subsetCells[entryIndex] : entryIndex;
        const double mass = hasMasses ? masses[cellIndex] : 1.0;
        quantitySum += initialColumns[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
        massAreaSum += mass * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanSpecific = quantitySum / massAreaSum;
    double residualNormSquared = 0.0;
    double rightHandSideNormSquared = 0.0;
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const std::size_t cellIndex = useSubset ? subsetCells[entryIndex] : entryIndex;
        const double mass = hasMasses ? masses[cellIndex] : 1.0;
        const double anomalyRightHandSide =
            grid.cellAreasSquareMeters[cellIndex] * (initialColumns[cellIndex] - meanSpecific * mass);
        residualNormSquared += residualVector[cellIndex] * residualVector[cellIndex];
        rightHandSideNormSquared += anomalyRightHandSide * anomalyRightHandSide;
    }
    return std::sqrt(residualNormSquared / std::max(rightHandSideNormSquared, 1.0e-300));
}

} // namespace derivean::simulation::test
