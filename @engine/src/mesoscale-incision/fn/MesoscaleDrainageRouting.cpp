#include "mesoscale-incision/fn/MesoscaleDrainageRouting.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

namespace {

struct FloodFrontierOrder {
    [[nodiscard]] bool operator()(const detail::FloodFrontierNode& first,
                                  const detail::FloodFrontierNode& second) const noexcept {
        if (first.routedElevationMeters != second.routedElevationMeters) {
            return first.routedElevationMeters > second.routedElevationMeters;
        }
        return first.nodeIndex > second.nodeIndex;
    }
};

void computeDepressionFreeSurface(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& graph,
                                  detail::MesoscaleTileSolverWorkspace& workspace) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    graph.routedElevationMeters.assign(nodeCount, 0.0);
    graph.priorityFloodVisited.assign(nodeCount, 0U);
    graph.priorityFloodOrder.clear();
    graph.priorityFloodOrder.reserve(nodeCount);
    graph.priorityFloodRank.assign(nodeCount, std::numeric_limits<std::uint32_t>::max());

    auto& openHeap = workspace.priorityFloodOpenHeap;
    auto& pitEntries = workspace.priorityFloodPitEntries;
    openHeap.clear();
    openHeap.reserve(nodeCount);
    pitEntries.clear();
    pitEntries.reserve(nodeCount / 4U);
    constexpr FloodFrontierOrder openHeapOrder{};

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (detail::isPinnedOrOutletTileNode(tile, rowIndex, columnIndex, nodeIndex)) {
                graph.priorityFloodVisited[nodeIndex] = 1U;
                graph.routedElevationMeters[nodeIndex] = tile.surfaceElevationMeters[nodeIndex];
                openHeap.push_back(detail::FloodFrontierNode{
                    .routedElevationMeters = tile.surfaceElevationMeters[nodeIndex],
                    .nodeIndex = nodeIndex,
                });
            }
        }
    }
    std::make_heap(openHeap.begin(), openHeap.end(), openHeapOrder);

    constexpr std::array<std::int32_t, 8U> rowSteps{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<std::int32_t, 8U> columnSteps{-1, 0, 1, -1, 1, -1, 0, 1};
    const auto gridSideSigned = static_cast<std::int32_t>(gridSide);
    std::size_t pitCursor = 0U;

    while (pitCursor < pitEntries.size() || !openHeap.empty()) {
        detail::FloodFrontierNode current{};
        if (pitCursor < pitEntries.size()) {
            current = pitEntries[pitCursor++];
        } else {
            std::pop_heap(openHeap.begin(), openHeap.end(), openHeapOrder);
            current = openHeap.back();
            openHeap.pop_back();
        }
        graph.priorityFloodRank[current.nodeIndex] = static_cast<std::uint32_t>(graph.priorityFloodOrder.size());
        graph.priorityFloodOrder.push_back(current.nodeIndex);

        const auto currentRow = static_cast<std::int32_t>(current.nodeIndex / gridSide);
        const auto currentColumn = static_cast<std::int32_t>(current.nodeIndex % gridSide);
        const double minimumNeighborElevation =
            std::max(current.routedElevationMeters + minimumRoutingSpillIncrementMeters,
                     std::nextafter(current.routedElevationMeters, std::numeric_limits<double>::infinity()));

        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const std::int32_t nextRow = currentRow + rowSteps[directionIndex];
            const std::int32_t nextColumn = currentColumn + columnSteps[directionIndex];
            if (nextRow < 0 || nextRow >= gridSideSigned || nextColumn < 0 || nextColumn >= gridSideSigned) {
                continue;
            }
            const std::uint32_t neighborIndex =
                static_cast<std::uint32_t>(nextRow) * gridSide + static_cast<std::uint32_t>(nextColumn);
            if (graph.priorityFloodVisited[neighborIndex] != 0U) {
                continue;
            }
            graph.priorityFloodVisited[neighborIndex] = 1U;
            const double neighborSurfaceMeters = tile.surfaceElevationMeters[neighborIndex];
            if (neighborSurfaceMeters <= minimumNeighborElevation) {
                graph.routedElevationMeters[neighborIndex] = minimumNeighborElevation;
                pitEntries.push_back(detail::FloodFrontierNode{
                    .routedElevationMeters = minimumNeighborElevation,
                    .nodeIndex = neighborIndex,
                });
            } else {
                graph.routedElevationMeters[neighborIndex] = neighborSurfaceMeters;
                openHeap.push_back(detail::FloodFrontierNode{
                    .routedElevationMeters = neighborSurfaceMeters,
                    .nodeIndex = neighborIndex,
                });
                std::push_heap(openHeap.begin(), openHeap.end(), openHeapOrder);
            }
        }
    }
}

void buildSteepestDescentStack(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& graph,
                               detail::MesoscaleTileSolverWorkspace& workspace) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const double cardinalStepMeters = std::max(tile.nodeSpacingMeters, 1.0);
    const double diagonalStepMeters = cardinalStepMeters * std::sqrt(2.0);
    constexpr std::array<std::int32_t, 8U> rowSteps{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<std::int32_t, 8U> columnSteps{-1, 0, 1, -1, 1, -1, 0, 1};

    graph.receiverNodeIndices.assign(nodeCount, 0U);
    graph.receiverDistanceMeters.assign(nodeCount, cardinalStepMeters);
    graph.donorCounts.assign(nodeCount, 0U);

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            if (detail::isPinnedOrOutletTileNode(tile, rowIndex, columnIndex, nodeIndex)) {
                graph.receiverNodeIndices[nodeIndex] = nodeIndex;
                continue;
            }
            const double nodeElevation = graph.routedElevationMeters[nodeIndex];
            std::uint32_t steepestReceiver = nodeIndex;
            double steepestSlope = 0.0;
            double steepestDistance = cardinalStepMeters;

            for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
                const auto nextRow =
                    static_cast<std::uint32_t>(static_cast<std::int32_t>(rowIndex) + rowSteps[directionIndex]);
                const auto nextColumn =
                    static_cast<std::uint32_t>(static_cast<std::int32_t>(columnIndex) + columnSteps[directionIndex]);
                const std::uint32_t neighborIndex = nextRow * gridSide + nextColumn;
                const double dropMeters = nodeElevation - graph.routedElevationMeters[neighborIndex];
                if (!(dropMeters > 0.0)) {
                    continue;
                }
                const bool isDiagonal = rowSteps[directionIndex] != 0 && columnSteps[directionIndex] != 0;
                const double stepLengthMeters = isDiagonal ? diagonalStepMeters : cardinalStepMeters;
                const double candidateSlope = dropMeters / stepLengthMeters;
                if (candidateSlope > steepestSlope) {
                    steepestSlope = candidateSlope;
                    steepestReceiver = neighborIndex;
                    steepestDistance = stepLengthMeters;
                }
            }
            graph.receiverNodeIndices[nodeIndex] = steepestReceiver;
            graph.receiverDistanceMeters[nodeIndex] = steepestDistance;
            if (steepestReceiver != nodeIndex) {
                ++graph.donorCounts[steepestReceiver];
            }
        }
    }

    graph.donorOffsets.resize(nodeCount + 1U);
    auto& writeCursor = workspace.donorWriteCursor;
    writeCursor.assign(nodeCount, 0U);
    std::uint32_t totalLinks = 0U;
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        graph.donorOffsets[nodeIndex] = totalLinks;
        writeCursor[nodeIndex] = totalLinks;
        totalLinks += graph.donorCounts[nodeIndex];
    }
    graph.donorOffsets[nodeCount] = totalLinks;
    graph.donorNodeIndices.resize(totalLinks);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const std::uint32_t receiver = graph.receiverNodeIndices[nodeIndex];
        if (receiver != nodeIndex) {
            graph.donorNodeIndices[writeCursor[receiver]++] = static_cast<std::uint32_t>(nodeIndex);
        }
    }

    graph.topologicalStack.clear();
    graph.topologicalStack.reserve(nodeCount);
    auto& workStack = workspace.topologicalWorkStack;
    workStack.clear();
    workStack.reserve(nodeCount);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (graph.receiverNodeIndices[nodeIndex] != nodeIndex) {
            continue;
        }
        workStack.push_back(static_cast<std::uint32_t>(nodeIndex));
        while (!workStack.empty()) {
            const std::uint32_t activeNode = workStack.back();
            workStack.pop_back();
            graph.topologicalStack.push_back(activeNode);
            for (std::uint32_t slot = graph.donorOffsets[activeNode]; slot < graph.donorOffsets[activeNode + 1U];
                 ++slot) {
                workStack.push_back(graph.donorNodeIndices[slot]);
            }
        }
    }
}

} // namespace

void buildMesoscaleDrainageAndDischarge(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& routingGraph) {
    routingGraph.gridSide = tile.gridSide;
    if (tile.gridSide == 0U) {
        return;
    }
    auto& workspace = detail::acquireMesoscaleTileSolverWorkspace();
    computeDepressionFreeSurface(tile, routingGraph, workspace);
    buildSteepestDescentStack(tile, routingGraph, workspace);
    accumulateMesoscaleDischarge(tile, routingGraph);
}

} // namespace derivean::engine::mesoscaleIncision
