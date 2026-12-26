#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

struct CellElevationSortKey {
    double elevationMeters = 0.0;
    std::uint32_t cellIndex = 0U;
};

struct DepressionMergeTreeBuildWorkspace {
    std::vector<CellElevationSortKey> elevationSortKeys;
    std::vector<std::uint8_t> visitedCell;
    std::vector<std::uint32_t> disjointSetParent;
    std::vector<std::uint32_t> disjointSetRank;
    std::vector<std::uint32_t> rootToTreeNode;
    std::vector<world::CompensatedSum> nodeAreaSums;
    std::vector<world::CompensatedSum> nodeRelativeElevationMomentSums;
};

inline void sortAllowedCellIndicesByElevation(std::uint32_t cellCount, std::span<const double> unloadedElevationMeters,
                                              std::span<const std::uint8_t> allowedCellMask,
                                              std::vector<CellElevationSortKey>& elevationSortKeys,
                                              std::vector<std::uint32_t>& sortedCellIndicesOut) {
    const bool useAllowedMask = allowedCellMask.size() == cellCount;
    elevationSortKeys.clear();
    elevationSortKeys.reserve(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!useAllowedMask || allowedCellMask[cellIndex] != 0U) {
            elevationSortKeys.push_back(CellElevationSortKey{
                .elevationMeters = unloadedElevationMeters[cellIndex],
                .cellIndex = cellIndex,
            });
        }
    }
    std::sort(elevationSortKeys.begin(), elevationSortKeys.end(),
              [](const CellElevationSortKey& leftKey, const CellElevationSortKey& rightKey) noexcept {
                  return (leftKey.elevationMeters < rightKey.elevationMeters) ||
                         (leftKey.elevationMeters == rightKey.elevationMeters &&
                          leftKey.cellIndex < rightKey.cellIndex);
              });
    sortedCellIndicesOut.resize(elevationSortKeys.size());
    for (std::size_t entryIndex = 0U; entryIndex < elevationSortKeys.size(); ++entryIndex) {
        sortedCellIndicesOut[entryIndex] = elevationSortKeys[entryIndex].cellIndex;
    }
}

inline void clearDepressionMergeTree(DepressionMergeTree& tree) noexcept {
    tree.unloadedElevationMeters.clear();
    tree.sortedCellIndices.clear();
    tree.downslopeReceiverCellIndices.clear();
    tree.leafPitCellIndices.clear();
    tree.cellOwnerNodeIndices.clear();
    tree.pitCellToLeafNodeIndices.clear();
    tree.nodes.clear();
    tree.childNodeIndices.clear();
}

inline void resetDepressionMergeTreeBuildWorkspace(DepressionMergeTreeBuildWorkspace& workspace,
                                                   std::uint32_t cellCount, std::size_t estimatedNodeCount) {
    workspace.visitedCell.assign(cellCount, 0U);
    workspace.disjointSetParent.resize(cellCount);
    std::iota(workspace.disjointSetParent.begin(), workspace.disjointSetParent.end(), 0U);
    workspace.disjointSetRank.assign(cellCount, 0U);
    workspace.rootToTreeNode.assign(cellCount, invalidDepressionNodeIndex);
    workspace.nodeAreaSums.clear();
    workspace.nodeRelativeElevationMomentSums.clear();
    workspace.nodeAreaSums.reserve(estimatedNodeCount);
    workspace.nodeRelativeElevationMomentSums.reserve(estimatedNodeCount);
}

} // namespace derivean::simulation::columnHydrosphere::detail
