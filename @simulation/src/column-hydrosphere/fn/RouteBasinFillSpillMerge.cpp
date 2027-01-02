// Cohesive hierarchical depression Fill-Spill-Merge water routing driver (255 lines): propagates depression overflow
// volumes through the merge tree with pooled scratch and projects equilibrium free-surface levels onto host columns.
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMergeInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

[[nodiscard]] std::uint32_t findFirstUnfilledSibling(const DepressionMergeTree& mergeTree,
                                                     std::uint32_t parentNodeIndex,
                                                     std::vector<std::uint32_t>& nextUnfilledChildOffset,
                                                     const std::vector<std::uint8_t>& nodeIsFull) noexcept {
    const DepressionTreeNode& parentNode = mergeTree.nodes[parentNodeIndex];
    std::uint32_t& offset = nextUnfilledChildOffset[parentNodeIndex];
    while (offset < parentNode.childCount) {
        const std::uint32_t siblingNodeIndex = mergeTree.childNodeIndices[parentNode.firstChildOffset + offset];
        if (nodeIsFull[siblingNodeIndex] == 0U) {
            return siblingNodeIndex;
        }
        ++offset;
    }
    return invalidDepressionNodeIndex;
}

[[nodiscard]] std::uint32_t resolveUnfilledReceivingBasin(const DepressionMergeTree& mergeTree,
                                                          std::uint32_t siblingRootNodeIndex,
                                                          std::vector<std::uint32_t>& activeOwner,
                                                          std::vector<std::uint32_t>& nextUnfilledChildOffset,
                                                          const std::vector<std::uint8_t>& nodeIsFull) noexcept {
    std::uint32_t currentNode =
        detail::findActiveBasinOwner(activeOwner, mergeTree.nodes[siblingRootNodeIndex].entryLeafNodeIndex);
    while (nodeIsFull[currentNode] != 0U && currentNode != siblingRootNodeIndex) {
        const std::uint32_t parentNodeIndex = mergeTree.nodes[currentNode].parentNodeIndex;
        if (parentNodeIndex == invalidDepressionNodeIndex) {
            break;
        }
        const std::uint32_t nextSibling =
            findFirstUnfilledSibling(mergeTree, parentNodeIndex, nextUnfilledChildOffset, nodeIsFull);
        if (nextSibling == invalidDepressionNodeIndex) {
            break;
        }
        currentNode = detail::findActiveBasinOwner(activeOwner, mergeTree.nodes[nextSibling].entryLeafNodeIndex);
    }
    return currentNode;
}

void propagateFillSpillMergeVolumes(const DepressionMergeTree& mergeTree, std::vector<double>& nodeEffectiveWaterVolume,
                                    std::vector<std::uint32_t>& activeOwner,
                                    detail::BasinFillSpillMergeWorkspace& workspace) {
    const std::size_t nodeCount = mergeTree.nodes.size();
    detail::resetBasinPropagationWorkspace(workspace, nodeCount);
    auto& nodeIsFull = workspace.nodeIsFull;
    auto& nodeQueued = workspace.nodeQueued;
    auto& nextUnfilledChildOffset = workspace.nextUnfilledChildOffset;
    auto& overflowQueue = workspace.overflowQueue;

    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const DepressionTreeNode& node = mergeTree.nodes[nodeIndex];
        if (node.parentNodeIndex != invalidDepressionNodeIndex &&
            nodeEffectiveWaterVolume[nodeIndex] > node.spillCapacityEffectiveVolumeCubicMeters) {
            overflowQueue.push_back(nodeIndex);
            nodeQueued[nodeIndex] = 1U;
        }
    }

    std::size_t queueHead = 0U;
    while (queueHead < overflowQueue.size()) {
        const std::uint32_t nodeIndex = overflowQueue[queueHead++];
        nodeQueued[nodeIndex] = 0U;
        if (detail::findActiveBasinOwner(activeOwner, nodeIndex) != nodeIndex) {
            continue;
        }
        const DepressionTreeNode& node = mergeTree.nodes[nodeIndex];
        if (node.parentNodeIndex == invalidDepressionNodeIndex) {
            continue;
        }
        const double capacity = node.spillCapacityEffectiveVolumeCubicMeters;
        if (!(nodeEffectiveWaterVolume[nodeIndex] > capacity)) {
            continue;
        }

        nodeIsFull[nodeIndex] = 1U;
        const std::uint32_t parentNodeIndex = node.parentNodeIndex;
        const std::uint32_t receivingSibling =
            findFirstUnfilledSibling(mergeTree, parentNodeIndex, nextUnfilledChildOffset, nodeIsFull);
        if (receivingSibling != invalidDepressionNodeIndex) {
            const double excessVolume = nodeEffectiveWaterVolume[nodeIndex] - capacity;
            nodeEffectiveWaterVolume[nodeIndex] = capacity;
            const std::uint32_t targetBasin = resolveUnfilledReceivingBasin(mergeTree, receivingSibling, activeOwner,
                                                                            nextUnfilledChildOffset, nodeIsFull);
            nodeEffectiveWaterVolume[targetBasin] += excessVolume;
            const DepressionTreeNode& targetNode = mergeTree.nodes[targetBasin];
            if (targetNode.parentNodeIndex != invalidDepressionNodeIndex &&
                nodeEffectiveWaterVolume[targetBasin] > targetNode.spillCapacityEffectiveVolumeCubicMeters &&
                nodeQueued[targetBasin] == 0U) {
                overflowQueue.push_back(targetBasin);
                nodeQueued[targetBasin] = 1U;
            }
        } else {
            const DepressionTreeNode& parentNode = mergeTree.nodes[parentNodeIndex];
            world::CompensatedSum mergedVolumeSum{};
            for (std::uint32_t childOffset = 0U; childOffset < parentNode.childCount; ++childOffset) {
                const std::uint32_t childNodeIndex =
                    mergeTree.childNodeIndices[parentNode.firstChildOffset + childOffset];
                world::accumulate(mergedVolumeSum, nodeEffectiveWaterVolume[childNodeIndex]);
                nodeEffectiveWaterVolume[childNodeIndex] = 0.0;
                activeOwner[childNodeIndex] = parentNodeIndex;
            }
            nodeEffectiveWaterVolume[parentNodeIndex] += world::combined(mergedVolumeSum);
            if (parentNode.parentNodeIndex != invalidDepressionNodeIndex &&
                nodeEffectiveWaterVolume[parentNodeIndex] > parentNode.spillCapacityEffectiveVolumeCubicMeters &&
                nodeQueued[parentNodeIndex] == 0U) {
                overflowQueue.push_back(parentNodeIndex);
                nodeQueued[parentNodeIndex] = 1U;
            }
        }
    }
}

} // namespace

ColumnHydrosphereStepSummary routeBasinFillSpillMerge(planetColumns::PlanetColumns& columns,
                                                      const DepressionMergeTree& mergeTree,
                                                      std::span<const double> inputColumnWaterMassKilograms,
                                                      bool applyCoupledWaterLoadIsostasy, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return {};
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t nodeCount = mergeTree.nodes.size();
    if (inputColumnWaterMassKilograms.size() != cellCount || mergeTree.unloadedElevationMeters.size() != cellCount ||
        nodeCount == 0U) {
        return {};
    }

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double effectiveLoadFactor = applyCoupledWaterLoadIsostasy ? (waterDensity / mantleDensity) : 0.0;
    const double effectiveVolumeFactor = 1.0 - effectiveLoadFactor;

    // 1. Route initial per-column water mass down steepest descent into leaf pits in effective isostatic volume units.
    thread_local scratchMemory::ManagedThreadLocalScratch<detail::BasinFillSpillMergeWorkspace> workspaceScratch{};
    auto& workspace = workspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<detail::BasinFillSpillMergeWorkspace> pooledRoutingWorkspace(
        workspace, cellCount, nodeCount);
    workspace.nodeEffectiveWaterVolume.assign(nodeCount, 0.0);
    workspace.leafVolumeSums.assign(nodeCount, world::CompensatedSum{});
    auto& nodeEffectiveWaterVolume = workspace.nodeEffectiveWaterVolume;
    auto& leafVolumeSums = workspace.leafVolumeSums;
    world::CompensatedSum targetTotalWaterMassSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double columnWaterMass = std::max(0.0, inputColumnWaterMassKilograms[cellIndex]);
        if (!(columnWaterMass > 0.0)) {
            continue;
        }
        const std::uint32_t leafPitCell = mergeTree.leafPitCellIndices[cellIndex];
        if (leafPitCell == invalidHydrologicCellIndex) {
            continue;
        }
        const std::uint32_t leafNodeIndex = mergeTree.pitCellToLeafNodeIndices[leafPitCell];
        if (leafNodeIndex == invalidDepressionNodeIndex) {
            continue;
        }
        world::accumulate(targetTotalWaterMassSum, columnWaterMass);
        const double effectiveVolume = (columnWaterMass / waterDensity) * effectiveVolumeFactor;
        world::accumulate(leafVolumeSums[leafNodeIndex], effectiveVolume);
    }
    const double targetTotalWaterMass = world::combined(targetTotalWaterMassSum);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        nodeEffectiveWaterVolume[nodeIndex] = world::combined(leafVolumeSums[nodeIndex]);
    }

    // 2. Run exact Barnes, Callaghan & Wickert (2021) Fill-Spill-Merge propagation across the depression hierarchy.
    workspace.activeOwner.resize(nodeCount);
    auto& activeOwner = workspace.activeOwner;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        activeOwner[nodeIndex] = nodeIndex;
    }
    if (targetTotalWaterMass > 0.0) {
        propagateFillSpillMergeVolumes(mergeTree, nodeEffectiveWaterVolume, activeOwner, workspace);
    }

    // 3. Solve exact closed-form piecewise-linear relative equipotential level (H_tilde_b - z_min_b) per active wet
    //    basin in one ascending sweep with zero elevation-offset cancellation down to trace water depths.
    detail::resetBasinLevelSolverWorkspace(workspace, nodeCount);
    auto& runningAreaSums = workspace.runningAreaSums;
    auto& runningRelativeMomentSums = workspace.runningRelativeMomentSums;
    auto& basinMinimumElevationMeters = workspace.basinMinimumElevationMeters;
    auto& basinMinimumInitialized = workspace.basinMinimumInitialized;
    auto& resolvedRelativeLevelMeters = workspace.resolvedRelativeLevelMeters;
    auto& levelResolved = workspace.levelResolved;
    if (targetTotalWaterMass > 0.0) {
        for (const std::uint32_t cellIndex : mergeTree.sortedCellIndices) {
            const std::uint32_t ownerNode = mergeTree.cellOwnerNodeIndices[cellIndex];
            if (ownerNode == invalidDepressionNodeIndex) {
                continue;
            }
            const std::uint32_t basinNode = detail::findActiveBasinOwner(activeOwner, ownerNode);
            const double basinWaterVolume = nodeEffectiveWaterVolume[basinNode];
            if (!(basinWaterVolume > 0.0) || levelResolved[basinNode] != 0U) {
                continue;
            }
            const double cellElevation = mergeTree.unloadedElevationMeters[cellIndex];
            if (basinMinimumInitialized[basinNode] == 0U) {
                basinMinimumElevationMeters[basinNode] = cellElevation;
                basinMinimumInitialized[basinNode] = 1U;
            }
            const double relativeCellElevation = std::max(0.0, cellElevation - basinMinimumElevationMeters[basinNode]);
            const double currentArea = world::combined(runningAreaSums[basinNode]);
            const double currentRelativeMoment = world::combined(runningRelativeMomentSums[basinNode]);
            if (currentArea > 0.0) {
                const double volumeAtCellElevation = relativeCellElevation * currentArea - currentRelativeMoment;
                if (volumeAtCellElevation >= basinWaterVolume) {
                    resolvedRelativeLevelMeters[basinNode] = (basinWaterVolume + currentRelativeMoment) / currentArea;
                    levelResolved[basinNode] = 1U;
                    continue;
                }
            }
            const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
            world::accumulate(runningAreaSums[basinNode], cellArea);
            world::accumulate(runningRelativeMomentSums[basinNode], cellArea * relativeCellElevation);
        }
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            if (activeOwner[nodeIndex] == nodeIndex && nodeEffectiveWaterVolume[nodeIndex] > 0.0 &&
                levelResolved[nodeIndex] == 0U) {
                const double finalArea = world::combined(runningAreaSums[nodeIndex]);
                if (finalArea > 0.0) {
                    const double finalRelativeMoment = world::combined(runningRelativeMomentSums[nodeIndex]);
                    resolvedRelativeLevelMeters[nodeIndex] =
                        (nodeEffectiveWaterVolume[nodeIndex] + finalRelativeMoment) / finalArea;
                    levelResolved[nodeIndex] = 1U;
                }
            }
        }
    }

    return detail::commitBasinWaterLevelsAndIsostasy(columns, mergeTree, activeOwner, nodeEffectiveWaterVolume,
                                                     basinMinimumElevationMeters, resolvedRelativeLevelMeters,
                                                     targetTotalWaterMass, effectiveLoadFactor, effectiveVolumeFactor,
                                                     applyCoupledWaterLoadIsostasy, workspace, workQueue);
}

} // namespace derivean::simulation::columnHydrosphere
