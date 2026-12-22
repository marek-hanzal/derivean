#include "column-fracture/fn/BisectOversizedRigidPlates.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::columnFracture {

std::uint32_t bisectAndSelectRigidPlates(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                         RigidPlateCoarseSpace& coarseSpace, std::uint32_t effectivePlateCap,
                                         bool skipWhenSinglePlate) {
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& componentCellLists = coarseSpace.scratchComponentCellLists;

    const std::size_t targetMaximumAggregateCells =
        std::max<std::size_t>(RigidPlateCoarseSpace::minimumCellsPerCoarsePlate * 4U, cellCount / 40U);
    while (componentCellLists.size() < effectivePlateCap) {
        std::size_t largestIndex = componentCellLists.size();
        std::size_t largestSize = targetMaximumAggregateCells;
        for (std::size_t componentIndex = 0U; componentIndex < componentCellLists.size(); ++componentIndex) {
            if (componentCellLists[componentIndex].size() > largestSize) {
                largestSize = componentCellLists[componentIndex].size();
                largestIndex = componentIndex;
            }
        }
        if (largestIndex >= componentCellLists.size()) {
            break;
        }
        const auto& parentCells = componentCellLists[largestIndex];
        core::Vector3Double meanDirection{};
        for (const std::uint32_t cellIndex : parentCells) {
            meanDirection = core::addVectors(meanDirection, grid.cellDirections[cellIndex]);
        }
        const double inverseParentCount = 1.0 / static_cast<double>(parentCells.size());
        meanDirection = core::scaleVector(meanDirection, inverseParentCount);

        double covariance[3][3] = {};
        for (const std::uint32_t cellIndex : parentCells) {
            const auto offset = core::subtractVectors(grid.cellDirections[cellIndex], meanDirection);
            const double values[3] = {offset.coordinateX, offset.coordinateY, offset.coordinateZ};
            for (std::size_t row = 0U; row < 3U; ++row) {
                for (std::size_t column = 0U; column < 3U; ++column) {
                    covariance[row][column] += values[row] * values[column];
                }
            }
        }
        core::Vector3Double splitAxis = core::normalizeVector(core::Vector3Double{1.0, 0.371390676, 0.731058578});
        for (std::uint32_t powerIteration = 0U; powerIteration < 8U; ++powerIteration) {
            const core::Vector3Double nextAxis{
                covariance[0][0] * splitAxis.coordinateX + covariance[0][1] * splitAxis.coordinateY +
                    covariance[0][2] * splitAxis.coordinateZ,
                covariance[1][0] * splitAxis.coordinateX + covariance[1][1] * splitAxis.coordinateY +
                    covariance[1][2] * splitAxis.coordinateZ,
                covariance[2][0] * splitAxis.coordinateX + covariance[2][1] * splitAxis.coordinateY +
                    covariance[2][2] * splitAxis.coordinateZ,
            };
            const double axisLength = core::computeVectorLength(nextAxis);
            if (!(axisLength > 1.0e-18)) {
                break;
            }
            splitAxis = core::scaleVector(nextAxis, 1.0 / axisLength);
        }

        std::vector<std::uint32_t> leftCells;
        std::vector<std::uint32_t> rightCells;
        leftCells.reserve(parentCells.size() / 2U + 1U);
        rightCells.reserve(parentCells.size() / 2U + 1U);
        for (const std::uint32_t cellIndex : parentCells) {
            const double projection = core::computeDotProduct(
                core::subtractVectors(grid.cellDirections[cellIndex], meanDirection), splitAxis);
            if (projection < 0.0) {
                leftCells.push_back(cellIndex);
            } else {
                rightCells.push_back(cellIndex);
            }
        }
        if (leftCells.size() < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate ||
            rightCells.size() < RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
            break;
        }
        componentCellLists[largestIndex] = std::move(leftCells);
        componentCellLists.push_back(std::move(rightCells));
    }

    auto& qualifyingComponents = coarseSpace.scratchQualifyingComponents;
    qualifyingComponents.clear();
    qualifyingComponents.reserve(componentCellLists.size());
    for (std::uint32_t componentIdentifier = 0U; componentIdentifier < componentCellLists.size();
         ++componentIdentifier) {
        if (componentCellLists[componentIdentifier].size() >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
            qualifyingComponents.push_back(componentIdentifier);
        }
    }
    if (qualifyingComponents.empty() || (skipWhenSinglePlate && qualifyingComponents.size() <= 1U)) {
        return 0U;
    }
    std::stable_sort(qualifyingComponents.begin(), qualifyingComponents.end(),
                     [&](std::uint32_t firstIdentifier, std::uint32_t secondIdentifier) {
                         return componentCellLists[firstIdentifier].size() >
                                componentCellLists[secondIdentifier].size();
                     });
    const std::uint32_t selectedCount =
        static_cast<std::uint32_t>(std::min<std::size_t>(qualifyingComponents.size(), effectivePlateCap));

    coarseSpace.cellPlateIndices.assign(cellCount, -1);
    for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
        for (const std::uint32_t cellIndex : componentCellLists[qualifyingComponents[plateIndex]]) {
            coarseSpace.cellPlateIndices[cellIndex] = static_cast<std::int32_t>(plateIndex);
        }
    }
    return selectedCount;
}

} // namespace derivean::simulation::columnFracture
