#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/DepressionMergeTreeInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

struct AdjacentComponentEntry {
    std::uint32_t disjointSetRoot = invalidHydrologicCellIndex;
    std::uint32_t treeNodeIndex = invalidDepressionNodeIndex;
    std::uint32_t lowestNeighborCellIndex = invalidHydrologicCellIndex;
};

[[nodiscard]] std::uint32_t findDisjointSetRoot(std::vector<std::uint32_t>& parent, std::uint32_t cellIndex) noexcept {
    std::uint32_t root = cellIndex;
    while (parent[root] != root) {
        root = parent[root];
    }
    std::uint32_t cursor = cellIndex;
    while (parent[cursor] != root) {
        const std::uint32_t next = parent[cursor];
        parent[cursor] = root;
        cursor = next;
    }
    return root;
}

} // namespace

void buildDepressionMergeTreeInto(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::span<const double> unloadedBedrockElevationMeters,
                                  std::span<const std::uint8_t> allowedCellMask, DepressionMergeTree& tree) {
    detail::clearDepressionMergeTree(tree);
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || unloadedBedrockElevationMeters.size() != cellCount) {
        return;
    }
    const bool useAllowedMask = allowedCellMask.size() == cellCount;
    const auto isCellAllowed = [&](std::uint32_t cellIndex) noexcept {
        return !useAllowedMask || allowedCellMask[cellIndex] != 0U;
    };

    tree.unloadedElevationMeters.assign(unloadedBedrockElevationMeters.begin(), unloadedBedrockElevationMeters.end());
    const auto isCellStrictlyLower = [&](std::uint32_t leftCell, std::uint32_t rightCell) noexcept {
        const double leftElevation = tree.unloadedElevationMeters[leftCell];
        const double rightElevation = tree.unloadedElevationMeters[rightCell];
        return (leftElevation < rightElevation) || (leftElevation == rightElevation && leftCell < rightCell);
    };

    thread_local scratchMemory::ManagedThreadLocalScratch<detail::DepressionMergeTreeBuildWorkspace> workspaceScratch{};
    auto& workspace = workspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<detail::DepressionMergeTreeBuildWorkspace> pooledBuildWorkspace(workspace,
                                                                                                         cellCount);
    detail::sortAllowedCellIndicesByElevation(cellCount, tree.unloadedElevationMeters, allowedCellMask,
                                              workspace.elevationSortKeys, tree.sortedCellIndices);

    tree.downslopeReceiverCellIndices.assign(cellCount, invalidHydrologicCellIndex);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!isCellAllowed(cellIndex)) {
            continue;
        }
        std::uint32_t lowestCell = cellIndex;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex < cellCount && isCellAllowed(neighborIndex) &&
                isCellStrictlyLower(neighborIndex, lowestCell)) {
                lowestCell = neighborIndex;
            }
        }
        tree.downslopeReceiverCellIndices[cellIndex] = lowestCell;
    }

    tree.leafPitCellIndices.assign(cellCount, invalidHydrologicCellIndex);
    for (const std::uint32_t cellIndex : tree.sortedCellIndices) {
        const std::uint32_t receiver = tree.downslopeReceiverCellIndices[cellIndex];
        tree.leafPitCellIndices[cellIndex] = (receiver == cellIndex) ? cellIndex : tree.leafPitCellIndices[receiver];
    }

    const std::size_t estimatedNodes = tree.sortedCellIndices.size() / 4U + 16U;
    detail::resetDepressionMergeTreeBuildWorkspace(workspace, cellCount, estimatedNodes);
    tree.cellOwnerNodeIndices.assign(cellCount, invalidDepressionNodeIndex);
    tree.pitCellToLeafNodeIndices.assign(cellCount, invalidDepressionNodeIndex);
    tree.nodes.reserve(estimatedNodes);
    tree.childNodeIndices.reserve(estimatedNodes);

    auto& visitedCell = workspace.visitedCell;
    auto& disjointSetParent = workspace.disjointSetParent;
    auto& disjointSetRank = workspace.disjointSetRank;
    auto& rootToTreeNode = workspace.rootToTreeNode;
    auto& nodeAreaSums = workspace.nodeAreaSums;
    auto& nodeRelativeElevationMomentSums = workspace.nodeRelativeElevationMomentSums;

    const auto uniteComponents = [&](std::uint32_t firstRoot, std::uint32_t secondRoot) noexcept -> std::uint32_t {
        if (firstRoot == secondRoot) {
            return firstRoot;
        }
        if (disjointSetRank[firstRoot] < disjointSetRank[secondRoot]) {
            disjointSetParent[firstRoot] = secondRoot;
            return secondRoot;
        }
        disjointSetParent[secondRoot] = firstRoot;
        if (disjointSetRank[firstRoot] == disjointSetRank[secondRoot]) {
            ++disjointSetRank[firstRoot];
        }
        return firstRoot;
    };

    for (const std::uint32_t cellIndex : tree.sortedCellIndices) {
        const double cellElevation = tree.unloadedElevationMeters[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);

        std::array<AdjacentComponentEntry, 6U> adjacentComponents{};
        std::size_t adjacentCount = 0U;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex >= cellCount || visitedCell[neighborIndex] == 0U) {
                continue;
            }
            const std::uint32_t root = findDisjointSetRoot(disjointSetParent, neighborIndex);
            bool foundExisting = false;
            for (std::size_t entryIndex = 0U; entryIndex < adjacentCount; ++entryIndex) {
                if (adjacentComponents[entryIndex].disjointSetRoot == root) {
                    if (isCellStrictlyLower(neighborIndex, adjacentComponents[entryIndex].lowestNeighborCellIndex)) {
                        adjacentComponents[entryIndex].lowestNeighborCellIndex = neighborIndex;
                    }
                    foundExisting = true;
                    break;
                }
            }
            if (!foundExisting) {
                adjacentComponents[adjacentCount++] = AdjacentComponentEntry{
                    .disjointSetRoot = root,
                    .treeNodeIndex = rootToTreeNode[root],
                    .lowestNeighborCellIndex = neighborIndex,
                };
            }
        }

        visitedCell[cellIndex] = 1U;
        if (adjacentCount == 0U) {
            const auto leafNodeIndex = static_cast<std::uint32_t>(tree.nodes.size());
            DepressionTreeNode leafNode{};
            leafNode.entryLeafNodeIndex = leafNodeIndex;
            leafNode.minimumElevationMeters = cellElevation;
            tree.nodes.push_back(leafNode);
            world::CompensatedSum areaSum{};
            world::accumulate(areaSum, cellArea);
            nodeAreaSums.push_back(areaSum);
            nodeRelativeElevationMomentSums.emplace_back();
            rootToTreeNode[cellIndex] = leafNodeIndex;
            tree.cellOwnerNodeIndices[cellIndex] = leafNodeIndex;
            tree.pitCellToLeafNodeIndices[cellIndex] = leafNodeIndex;
            continue;
        }
        if (adjacentCount == 1U) {
            const std::uint32_t existingRoot = adjacentComponents[0U].disjointSetRoot;
            const std::uint32_t nodeIndex = adjacentComponents[0U].treeNodeIndex;
            const double relativeElevation =
                std::max(0.0, cellElevation - tree.nodes[nodeIndex].minimumElevationMeters);
            world::accumulate(nodeAreaSums[nodeIndex], cellArea);
            world::accumulate(nodeRelativeElevationMomentSums[nodeIndex], cellArea * relativeElevation);
            const std::uint32_t mergedRoot = uniteComponents(existingRoot, cellIndex);
            rootToTreeNode[mergedRoot] = nodeIndex;
            tree.cellOwnerNodeIndices[cellIndex] = nodeIndex;
            continue;
        }

        std::sort(adjacentComponents.begin(), adjacentComponents.begin() + static_cast<std::ptrdiff_t>(adjacentCount),
                  [&](const AdjacentComponentEntry& left, const AdjacentComponentEntry& right) noexcept {
                      return isCellStrictlyLower(left.lowestNeighborCellIndex, right.lowestNeighborCellIndex);
                  });

        double parentMinimumElevation = cellElevation;
        for (std::size_t entryIndex = 0U; entryIndex < adjacentCount; ++entryIndex) {
            parentMinimumElevation =
                std::min(parentMinimumElevation,
                         tree.nodes[adjacentComponents[entryIndex].treeNodeIndex].minimumElevationMeters);
        }
        const auto parentNodeIndex = static_cast<std::uint32_t>(tree.nodes.size());
        DepressionTreeNode parentNode{};
        parentNode.firstChildOffset = static_cast<std::uint32_t>(tree.childNodeIndices.size());
        parentNode.childCount = static_cast<std::uint32_t>(adjacentCount);
        parentNode.minimumElevationMeters = parentMinimumElevation;

        world::CompensatedSum parentAreaSum{};
        world::CompensatedSum parentRelativeMomentSum{};
        world::accumulate(parentAreaSum, cellArea);
        world::accumulate(parentRelativeMomentSum, cellArea * std::max(0.0, cellElevation - parentMinimumElevation));
        std::uint32_t mergedRoot = cellIndex;
        for (std::size_t entryIndex = 0U; entryIndex < adjacentCount; ++entryIndex) {
            const AdjacentComponentEntry& entry = adjacentComponents[entryIndex];
            const std::uint32_t childNodeIndex = entry.treeNodeIndex;
            const double childArea = world::combined(nodeAreaSums[childNodeIndex]);
            const double childRelativeMoment = world::combined(nodeRelativeElevationMomentSums[childNodeIndex]);
            DepressionTreeNode& childNode = tree.nodes[childNodeIndex];
            childNode.parentNodeIndex = parentNodeIndex;
            childNode.spillCellIndex = cellIndex;
            childNode.spillElevationMeters = cellElevation;
            childNode.cumulativeAreaSquareMeters = childArea;
            childNode.cumulativeAreaTimesRelativeElevationCubicMeters = childRelativeMoment;
            const double childSpillHeight = std::max(0.0, cellElevation - childNode.minimumElevationMeters);
            childNode.spillCapacityEffectiveVolumeCubicMeters =
                std::max(0.0, childSpillHeight * childArea - childRelativeMoment);
            childNode.entryLeafNodeIndex =
                tree.pitCellToLeafNodeIndices[tree.leafPitCellIndices[entry.lowestNeighborCellIndex]];
            tree.childNodeIndices.push_back(childNodeIndex);
            world::accumulate(parentAreaSum, childArea);
            world::accumulate(parentRelativeMomentSum,
                              childRelativeMoment +
                                  childArea * std::max(0.0, childNode.minimumElevationMeters - parentMinimumElevation));
            mergedRoot = uniteComponents(mergedRoot, entry.disjointSetRoot);
        }
        parentNode.entryLeafNodeIndex = tree.nodes[adjacentComponents[0U].treeNodeIndex].entryLeafNodeIndex;
        tree.nodes.push_back(parentNode);
        nodeAreaSums.push_back(parentAreaSum);
        nodeRelativeElevationMomentSums.push_back(parentRelativeMomentSum);
        rootToTreeNode[mergedRoot] = parentNodeIndex;
        tree.cellOwnerNodeIndices[cellIndex] = parentNodeIndex;
    }

    for (std::size_t nodeIndex = 0U; nodeIndex < tree.nodes.size(); ++nodeIndex) {
        tree.nodes[nodeIndex].cumulativeAreaSquareMeters = world::combined(nodeAreaSums[nodeIndex]);
        tree.nodes[nodeIndex].cumulativeAreaTimesRelativeElevationCubicMeters =
            world::combined(nodeRelativeElevationMomentSums[nodeIndex]);
    }
}

DepressionMergeTree buildDepressionMergeTree(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                             std::span<const double> unloadedBedrockElevationMeters,
                                             std::span<const std::uint8_t> allowedCellMask) {
    DepressionMergeTree tree{};
    buildDepressionMergeTreeInto(grid, unloadedBedrockElevationMeters, allowedCellMask, tree);
    return tree;
}

} // namespace derivean::simulation::columnHydrosphere
