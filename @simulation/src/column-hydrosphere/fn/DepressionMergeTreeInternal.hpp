#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <hwy/contrib/sort/vqsort.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

struct DepressionMergeTreeBuildWorkspace {
    std::vector<hwy::uint128_t> elevationSortKeys;
    std::vector<std::uint8_t> visitedCell;
    std::vector<std::uint32_t> disjointSetParent;
    std::vector<std::uint32_t> disjointSetRank;
    std::vector<std::uint32_t> rootToTreeNode;
    std::vector<world::CompensatedSum> nodeAreaSums;
    std::vector<world::CompensatedSum> nodeRelativeElevationMomentSums;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(visitedCell, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(disjointSetParent, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(disjointSetRank, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(rootToTreeNode, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(visitedCell);
        scratchMemory::returnPooledVector(disjointSetParent);
        scratchMemory::returnPooledVector(disjointSetRank);
        scratchMemory::returnPooledVector(rootToTreeNode);
    }
};

// Maps finite IEEE-754 double to an unsigned 64-bit integer with strictly identical ascending order (canonicalizing
// -0.0 to +0.0 so tied elevations break deterministically by cellIndex in the low 64 bits).
[[nodiscard]] inline std::uint64_t encodeOrderPreservingDoubleKey(double value) noexcept {
    std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    if (bits == 0x8000000000000000ULL) {
        bits = 0ULL;
    }
    const std::uint64_t mask = (bits >> 63U) != 0ULL ? ~0ULL : 0x8000000000000000ULL;
    return bits ^ mask;
}

inline void sortAllowedCellIndicesByElevation(std::uint32_t cellCount, std::span<const double> unloadedElevationMeters,
                                              std::span<const std::uint8_t> allowedCellMask,
                                              std::vector<hwy::uint128_t>& elevationSortKeys,
                                              std::vector<std::uint32_t>& sortedCellIndicesOut) {
    const bool useAllowedMask = allowedCellMask.size() == cellCount;
    elevationSortKeys.clear();
    elevationSortKeys.reserve(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!useAllowedMask || allowedCellMask[cellIndex] != 0U) {
            elevationSortKeys.push_back(hwy::uint128_t{
                .lo = static_cast<std::uint64_t>(cellIndex),
                .hi = encodeOrderPreservingDoubleKey(unloadedElevationMeters[cellIndex]),
            });
        }
    }
    if (!elevationSortKeys.empty()) {
        hwy::VQSort(elevationSortKeys.data(), elevationSortKeys.size(), hwy::SortAscending{});
    }
    sortedCellIndicesOut.resize(elevationSortKeys.size());
    for (std::size_t entryIndex = 0U; entryIndex < elevationSortKeys.size(); ++entryIndex) {
        sortedCellIndicesOut[entryIndex] = static_cast<std::uint32_t>(elevationSortKeys[entryIndex].lo);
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
