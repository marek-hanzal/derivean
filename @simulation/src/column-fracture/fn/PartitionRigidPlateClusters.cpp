#include "column-fracture/fn/PartitionRigidPlateClusters.hpp"

#include "column-fracture/fn/BisectOversizedRigidPlates.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnFracture {

std::uint32_t partitionRigidPlateClusters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                          std::span<const double> edgeSpringStiffnessNewtonsPerMeter,
                                          std::span<const double> edgeDamage, RigidPlateCoarseSpace& coarseSpace,
                                          bool bisectOversizedPlates, std::uint32_t plateCountCap,
                                          core::WorkQueue* workQueue, bool skipWhenSinglePlate,
                                          std::span<const std::uint32_t> compactNeighborIndices,
                                          std::span<const std::array<std::uint32_t, 2U>> compactEdgeCellPairs) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const std::size_t parallelCellChunkSize =
        (cellCount >= 16384U) ? 2048U : planetColumns::deterministicColumnChunkSize;
    const std::size_t parallelEdgeChunkSize = (edgeCount >= 65536U) ? 8192U : planetColumns::deterministicEdgeChunkSize;

    // 1. Identify strong intra-plate connections in parallel (zero-scatter cell-gather for per-cell max spring).
    auto& cellMaximumSpring = coarseSpace.scratchCellMaximumSpring;
    cellMaximumSpring.resize(cellCount);
    double* cellMaximumSpringData = cellMaximumSpring.data();
    const double* edgeSpringData = edgeSpringStiffnessNewtonsPerMeter.data();
    const auto* neighborCounts = grid.cellPolygonVertexCounts.data();
    const auto* incidentEdges = grid.cellIncidentEdgeIndices.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, parallelCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                double maximumSpring = 0.0;
                const std::uint8_t neighborCount = neighborCounts[cellIndex];
                const auto& cellEdges = incidentEdges[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    maximumSpring = std::max(maximumSpring, edgeSpringData[cellEdges[slot]]);
                }
                cellMaximumSpringData[cellIndex] = maximumSpring;
            }
        });

    const bool hasDamage = (edgeDamage.size() == edgeCount);
    const bool hasCompactPairs = (compactEdgeCellPairs.size() == edgeCount);
    const bool hasCompactNeighbors = (compactNeighborIndices.size() == static_cast<std::size_t>(cellCount) * 6U);
    auto& edgeIsStrong = coarseSpace.scratchEdgeIsStrong;
    edgeIsStrong.resize(edgeCount);
    std::uint8_t* edgeIsStrongData = edgeIsStrong.data();
    const double* edgeDamageData = hasDamage ? edgeDamage.data() : nullptr;
    const auto* edgesData = grid.edges.data();
    const auto* compactPairsData = hasCompactPairs ? compactEdgeCellPairs.data() : nullptr;
    const std::uint32_t* compactNeighborsData = hasCompactNeighbors ? compactNeighborIndices.data() : nullptr;
    planetColumns::dispatchDeterministicChunks(
        edgeCount, parallelEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                std::uint8_t strong = 0U;
                const double stiffness = edgeSpringData[edgeIndex];
                if (stiffness > 0.0 && (!hasDamage || edgeDamageData[edgeIndex] < 0.35)) {
                    const std::uint32_t firstCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][0U] : edgesData[edgeIndex].firstCellIndex;
                    const std::uint32_t secondCell =
                        hasCompactPairs ? compactPairsData[edgeIndex][1U] : edgesData[edgeIndex].secondCellIndex;
                    const double referenceSpring =
                        std::max(cellMaximumSpringData[firstCell], cellMaximumSpringData[secondCell]);
                    if (referenceSpring > 0.0 && stiffness >= 0.40 * referenceSpring) {
                        strong = 1U;
                    }
                }
                edgeIsStrongData[edgeIndex] = strong;
            }
        });

    // 2. Deterministic breadth-first connected components in ascending cell index order. Discard sliver islands below
    //    minimumCellsPerCoarsePlate before bisection so tiny fault slivers never saturate maximumCoarsePlateCount.
    auto& rawComponent = coarseSpace.scratchRawComponent;
    rawComponent.assign(cellCount, -1);
    auto& breadthFirstQueue = coarseSpace.scratchBreadthFirstQueue;
    breadthFirstQueue.reserve(cellCount);
    auto& componentSizes = coarseSpace.scratchComponentSizes;
    componentSizes.clear();
    auto& componentCellLists = coarseSpace.scratchComponentCellLists;
    if (bisectOversizedPlates) {
        componentCellLists.clear();
    }

    std::int32_t nextComponentIdentifier = 0;
    for (std::uint32_t seedCell = 0U; seedCell < cellCount; ++seedCell) {
        if (rawComponent[seedCell] >= 0) {
            continue;
        }
        const std::int32_t componentIdentifier = nextComponentIdentifier++;
        rawComponent[seedCell] = componentIdentifier;
        breadthFirstQueue.clear();
        breadthFirstQueue.push_back(seedCell);
        std::size_t queueHead = 0U;
        while (queueHead < breadthFirstQueue.size()) {
            const std::uint32_t current = breadthFirstQueue[queueHead++];
            const std::uint8_t neighborCount = neighborCounts[current];
            const auto& cellEdges = incidentEdges[current];
            const std::size_t neighborBase = static_cast<std::size_t>(current) * 6U;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = cellEdges[slot];
                if (edgeIsStrongData[edgeIndex] == 0U) {
                    continue;
                }
                const std::uint32_t neighbor = hasCompactNeighbors ? compactNeighborsData[neighborBase + slot]
                                                                   : ((edgesData[edgeIndex].firstCellIndex == current)
                                                                          ? edgesData[edgeIndex].secondCellIndex
                                                                          : edgesData[edgeIndex].firstCellIndex);
                if (rawComponent[neighbor] < 0) {
                    rawComponent[neighbor] = componentIdentifier;
                    breadthFirstQueue.push_back(neighbor);
                }
            }
        }
        if (bisectOversizedPlates) {
            if (breadthFirstQueue.size() >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
                componentCellLists.push_back(breadthFirstQueue);
            }
        } else {
            componentSizes.push_back(static_cast<std::uint32_t>(breadthFirstQueue.size()));
        }
    }

    const std::uint32_t effectivePlateCap =
        std::clamp<std::uint32_t>(plateCountCap, 1U, RigidPlateCoarseSpace::maximumCoarsePlateCount);
    if (bisectOversizedPlates) {
        return bisectAndSelectRigidPlates(grid, coarseSpace, effectivePlateCap, skipWhenSinglePlate);
    }

    auto& qualifyingComponents = coarseSpace.scratchQualifyingComponents;
    qualifyingComponents.clear();
    qualifyingComponents.reserve(componentSizes.size());
    for (std::uint32_t componentIdentifier = 0U; componentIdentifier < componentSizes.size(); ++componentIdentifier) {
        if (componentSizes[componentIdentifier] >= RigidPlateCoarseSpace::minimumCellsPerCoarsePlate) {
            qualifyingComponents.push_back(componentIdentifier);
        }
    }
    if (qualifyingComponents.empty() || (skipWhenSinglePlate && qualifyingComponents.size() <= 1U)) {
        return 0U;
    }
    std::stable_sort(qualifyingComponents.begin(), qualifyingComponents.end(),
                     [&](std::uint32_t firstIdentifier, std::uint32_t secondIdentifier) {
                         return componentSizes[firstIdentifier] > componentSizes[secondIdentifier];
                     });
    const std::uint32_t selectedCount =
        static_cast<std::uint32_t>(std::min<std::size_t>(qualifyingComponents.size(), effectivePlateCap));

    auto& rawToSelectedPlate = coarseSpace.scratchRawToSelectedPlate;
    rawToSelectedPlate.assign(componentSizes.size(), -1);
    for (std::uint32_t plateIndex = 0U; plateIndex < selectedCount; ++plateIndex) {
        rawToSelectedPlate[qualifyingComponents[plateIndex]] = static_cast<std::int32_t>(plateIndex);
    }
    coarseSpace.cellPlateIndices.resize(cellCount);
    std::int32_t* plateIndexDestination = coarseSpace.cellPlateIndices.data();
    const std::int32_t* rawComponentData = rawComponent.data();
    const std::int32_t* remapData = rawToSelectedPlate.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, parallelCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginCell, std::size_t endCell) noexcept {
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::int32_t rawComponentIndex = rawComponentData[cellIndex];
                plateIndexDestination[cellIndex] = (rawComponentIndex >= 0) ? remapData[rawComponentIndex] : -1;
            }
        });
    return selectedCount;
}

} // namespace derivean::simulation::columnFracture
