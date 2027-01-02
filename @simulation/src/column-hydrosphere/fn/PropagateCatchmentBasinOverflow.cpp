#include "column-hydrosphere/fn/PropagateCatchmentBasinOverflow.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMergeInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {
namespace {

[[nodiscard]] bool isNodeWithinSubtree(const DepressionMergeTree& mergeTree, std::uint32_t nodeIndex,
                                       std::uint32_t targetSubtreeRoot) noexcept {
    std::uint32_t cursor = nodeIndex;
    while (cursor != invalidDepressionNodeIndex && cursor < targetSubtreeRoot) {
        cursor = mergeTree.nodes[cursor].parentNodeIndex;
    }
    return cursor == targetSubtreeRoot;
}

[[nodiscard]] std::uint32_t findNextOpenSibling(const DepressionMergeTree& mergeTree, std::uint32_t parentNodeIndex,
                                                std::vector<std::uint32_t>& nextChildOffset,
                                                const std::vector<std::uint8_t>& nodeOverflowed) noexcept {
    const DepressionTreeNode& parentNode = mergeTree.nodes[parentNodeIndex];
    std::uint32_t& offset = nextChildOffset[parentNodeIndex];
    while (offset < parentNode.childCount) {
        const std::uint32_t sibling = mergeTree.childNodeIndices[parentNode.firstChildOffset + offset];
        if (nodeOverflowed[sibling] == 0U) {
            return sibling;
        }
        ++offset;
    }
    return invalidDepressionNodeIndex;
}

[[nodiscard]] std::uint32_t findLowestSpillEntryNeighbor(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                         const DepressionMergeTree& mergeTree,
                                                         std::uint32_t spillCellIndex,
                                                         std::uint32_t targetSubtreeRoot) noexcept {
    std::uint32_t bestNeighbor = invalidHydrologicCellIndex;
    double bestElevation = std::numeric_limits<double>::infinity();
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[spillCellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[spillCellIndex][slot];
        if (neighbor >= grid.totalCellCount) {
            continue;
        }
        const std::uint32_t owner = mergeTree.cellOwnerNodeIndices[neighbor];
        if (owner == invalidDepressionNodeIndex || !isNodeWithinSubtree(mergeTree, owner, targetSubtreeRoot)) {
            continue;
        }
        const double elevation = mergeTree.unloadedElevationMeters[neighbor];
        if (bestNeighbor == invalidHydrologicCellIndex || elevation < bestElevation ||
            (elevation == bestElevation && neighbor < bestNeighbor)) {
            bestNeighbor = neighbor;
            bestElevation = elevation;
        }
    }
    return bestNeighbor;
}

} // namespace

void propagateCatchmentBasinOverflow(const planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
                                     std::span<const std::uint8_t> subBoilingMask,
                                     std::span<const std::uint8_t> isStandingWater,
                                     std::span<const double> grossPrecipitationMetersPerSecond,
                                     std::span<const double> potentialEvaporationMetersPerSecond,
                                     std::vector<double>& catchmentAreaInOut, std::vector<double>& runoffDischargeInOut,
                                     std::vector<std::uint32_t>& activeOwnerOut,
                                     std::vector<std::uint8_t>& nodeOverflowedOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t nodeCount = mergeTree.nodes.size();
    if (nodeCount == 0U) {
        return;
    }

    scratchMemory::ScopedPooledVector<std::uint8_t> nodeHasStandingWaterScratch(nodeCount);
    scratchMemory::ScopedPooledVector<world::CompensatedSum> nodeDeficitSumsScratch(nodeCount);
    auto& nodeHasStandingWater = nodeHasStandingWaterScratch.get();
    auto& nodeDeficitSums = nodeDeficitSumsScratch.get();
    nodeHasStandingWater.assign(nodeCount, 0U);
    nodeDeficitSums.assign(nodeCount, world::CompensatedSum{});
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint32_t owner = mergeTree.cellOwnerNodeIndices[cellIndex];
        if (owner == invalidDepressionNodeIndex) {
            continue;
        }
        if (isStandingWater[cellIndex] != 0U) {
            nodeHasStandingWater[owner] = 1U;
        } else if (subBoilingMask[cellIndex] != 0U) {
            const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
            const double localDeficit = std::max(0.0, potentialEvaporationMetersPerSecond[cellIndex] -
                                                          grossPrecipitationMetersPerSecond[cellIndex]);
            world::accumulate(nodeDeficitSums[owner], cellArea * localDeficit);
        }
    }

    scratchMemory::ScopedPooledVector<double> nodeEvaporativeDeficitScratch(nodeCount);
    auto& nodeEvaporativeDeficit = nodeEvaporativeDeficitScratch.get();
    nodeEvaporativeDeficit.assign(nodeCount, 0.0);
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const double deficit = world::combined(nodeDeficitSums[nodeIndex]);
        nodeEvaporativeDeficit[nodeIndex] = deficit;
        const std::uint32_t parent = mergeTree.nodes[nodeIndex].parentNodeIndex;
        if (parent != invalidDepressionNodeIndex) {
            nodeHasStandingWater[parent] |= nodeHasStandingWater[nodeIndex];
            world::accumulate(nodeDeficitSums[parent], deficit);
        }
    }

    scratchMemory::ScopedPooledVector<double> nodePendingAreaScratch(nodeCount);
    scratchMemory::ScopedPooledVector<double> nodePendingDischargeScratch(nodeCount);
    scratchMemory::ScopedPooledVector<std::uint32_t> nodeActivePitCellScratch(nodeCount);
    auto& nodePendingArea = nodePendingAreaScratch.get();
    auto& nodePendingDischarge = nodePendingDischargeScratch.get();
    auto& nodeActivePitCell = nodeActivePitCellScratch.get();
    nodePendingArea.assign(nodeCount, 0.0);
    nodePendingDischarge.assign(nodeCount, 0.0);
    nodeActivePitCell.assign(nodeCount, invalidHydrologicCellIndex);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isStandingWater[cellIndex] == 0U && mergeTree.downslopeReceiverCellIndices[cellIndex] == cellIndex) {
            const std::uint32_t leaf = mergeTree.pitCellToLeafNodeIndices[cellIndex];
            if (leaf != invalidDepressionNodeIndex) {
                nodePendingArea[leaf] = catchmentAreaInOut[cellIndex];
                nodePendingDischarge[leaf] = runoffDischargeInOut[cellIndex];
                nodeActivePitCell[leaf] = cellIndex;
            }
        }
    }

    scratchMemory::ScopedPooledVector<std::uint8_t> nodeQueuedScratch(nodeCount);
    scratchMemory::ScopedPooledVector<std::uint32_t> nextChildOffsetScratch(nodeCount);
    scratchMemory::ScopedPooledVector<std::uint32_t> overflowQueueScratch(nodeCount);
    auto& nodeQueued = nodeQueuedScratch.get();
    auto& nextChildOffset = nextChildOffsetScratch.get();
    auto& overflowQueue = overflowQueueScratch.get();
    nodeQueued.assign(nodeCount, 0U);
    nextChildOffset.assign(nodeCount, 0U);
    std::size_t overflowQueueHead = 0U;
    const auto maybeEnqueue = [&](std::uint32_t candidate) {
        if (mergeTree.nodes[candidate].parentNodeIndex != invalidDepressionNodeIndex &&
            nodeHasStandingWater[candidate] == 0U && nodePendingDischarge[candidate] > 0.0 &&
            nodePendingDischarge[candidate] > nodeEvaporativeDeficit[candidate] && nodeQueued[candidate] == 0U) {
            overflowQueue.push_back(candidate);
            nodeQueued[candidate] = 1U;
        }
    };
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        maybeEnqueue(nodeIndex);
    }

    while (overflowQueueHead < overflowQueue.size()) {
        const std::uint32_t nodeIndex = overflowQueue[overflowQueueHead++];
        nodeQueued[nodeIndex] = 0U;
        if (findActiveBasinOwner(activeOwnerOut, nodeIndex) != nodeIndex) {
            continue;
        }
        const DepressionTreeNode& node = mergeTree.nodes[nodeIndex];
        if (node.parentNodeIndex == invalidDepressionNodeIndex || nodeHasStandingWater[nodeIndex] != 0U ||
            !(nodePendingDischarge[nodeIndex] > 0.0) ||
            !(nodePendingDischarge[nodeIndex] > nodeEvaporativeDeficit[nodeIndex])) {
            continue;
        }

        nodeOverflowedOut[nodeIndex] = 1U;
        const std::uint32_t parentNodeIndex = node.parentNodeIndex;
        const std::uint32_t receivingSibling =
            findNextOpenSibling(mergeTree, parentNodeIndex, nextChildOffset, nodeOverflowedOut);
        if (receivingSibling == invalidDepressionNodeIndex) {
            const DepressionTreeNode& parentNode = mergeTree.nodes[parentNodeIndex];
            for (std::uint32_t childOffset = 0U; childOffset < parentNode.childCount; ++childOffset) {
                const std::uint32_t child = mergeTree.childNodeIndices[parentNode.firstChildOffset + childOffset];
                nodePendingArea[parentNodeIndex] += nodePendingArea[child];
                nodePendingDischarge[parentNodeIndex] += nodePendingDischarge[child];
                nodePendingArea[child] = 0.0;
                nodePendingDischarge[child] = 0.0;
                activeOwnerOut[child] = parentNodeIndex;
            }
            nodeActivePitCell[parentNodeIndex] = nodeActivePitCell[nodeIndex];
            maybeEnqueue(parentNodeIndex);
            continue;
        }

        const double spillArea = nodePendingArea[nodeIndex];
        const double spillDischarge = nodePendingDischarge[nodeIndex];
        nodePendingArea[nodeIndex] = 0.0;
        nodePendingDischarge[nodeIndex] = 0.0;

        std::uint32_t currentSpillCell = node.spillCellIndex;
        std::uint32_t currentTargetSubtree = receivingSibling;
        for (std::size_t hopIndex = 0U; hopIndex < nodeCount; ++hopIndex) {
            const std::uint32_t entryCell =
                findLowestSpillEntryNeighbor(grid, mergeTree, currentSpillCell, currentTargetSubtree);
            if (entryCell == invalidHydrologicCellIndex) {
                break;
            }
            std::uint32_t cursor = entryCell;
            for (std::uint32_t step = 0U; step < cellCount; ++step) {
                catchmentAreaInOut[cursor] += spillArea;
                runoffDischargeInOut[cursor] += spillDischarge;
                if (isStandingWater[cursor] != 0U) {
                    break;
                }
                const std::uint32_t receiver = mergeTree.downslopeReceiverCellIndices[cursor];
                if (receiver == invalidHydrologicCellIndex || receiver == cursor) {
                    break;
                }
                cursor = receiver;
            }
            if (isStandingWater[cursor] != 0U) {
                break;
            }
            const std::uint32_t targetLeaf = mergeTree.pitCellToLeafNodeIndices[cursor];
            if (targetLeaf == invalidDepressionNodeIndex) {
                break;
            }
            const std::uint32_t targetActive = findActiveBasinOwner(activeOwnerOut, targetLeaf);
            if (nodeOverflowedOut[targetActive] == 0U) {
                const std::uint32_t activePit = nodeActivePitCell[targetActive];
                if (activePit != invalidHydrologicCellIndex && activePit != cursor) {
                    catchmentAreaInOut[activePit] += spillArea;
                    runoffDischargeInOut[activePit] += spillDischarge;
                }
                nodePendingArea[targetActive] += spillArea;
                nodePendingDischarge[targetActive] += spillDischarge;
                maybeEnqueue(targetActive);
                break;
            }
            const std::uint32_t nextParent = mergeTree.nodes[targetActive].parentNodeIndex;
            if (nextParent == invalidDepressionNodeIndex) {
                break;
            }
            currentSpillCell = mergeTree.nodes[targetActive].spillCellIndex;
            currentTargetSubtree = findNextOpenSibling(mergeTree, nextParent, nextChildOffset, nodeOverflowedOut);
            if (currentTargetSubtree == invalidDepressionNodeIndex) {
                break;
            }
        }
    }
}

} // namespace derivean::simulation::columnHydrosphere::detail
