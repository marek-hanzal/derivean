#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <cstddef>
#include <cstdint>
#include <numeric>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

struct DepressionMergeTreeBuildWorkspace {
    std::vector<std::uint8_t> visitedCell;
    std::vector<std::uint32_t> disjointSetParent;
    std::vector<std::uint32_t> disjointSetRank;
    std::vector<std::uint32_t> rootToTreeNode;
    std::vector<world::CompensatedSum> nodeAreaSums;
    std::vector<world::CompensatedSum> nodeRelativeElevationMomentSums;
};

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
