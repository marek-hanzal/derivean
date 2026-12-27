#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::regionalLandscape {

namespace detail {

struct PriorityFloodMinHeapOrder {
    [[nodiscard]] bool operator()(const PriorityFloodHeapEntry& first,
                                  const PriorityFloodHeapEntry& second) const noexcept {
        if (first.elevationMeters != second.elevationMeters) {
            return first.elevationMeters > second.elevationMeters;
        }
        return first.nodeIndex > second.nodeIndex;
    }
};

} // namespace detail

// Deterministic Priority-Flood Algorithm 2 (Barnes, Lehman & Mulla 2014, Computers & Geosciences 62:117-127,
// DOI 10.1016/j.cageo.2013.04.024) using a min-heap with deterministic node-index tie-breaking and a FIFO pit queue.
// Produces a strictly depression-free routedElevationMeters surface while preserving exact basin lakeWaterDepthMeters.
inline void computePriorityFloodRouting(std::uint32_t gridSide, RegionalSolverWorkspace& workspace) noexcept {
    const std::uint32_t nodeCount = gridSide * gridSide;
    auto& closed = workspace.priorityFloodClosed;
    auto& floodOrder = workspace.priorityFloodOrder;
    auto& floodRank = workspace.priorityFloodRank;
    auto& openHeap = workspace.priorityFloodOpenHeap;
    auto& pitQueue = workspace.priorityFloodPitQueue;
    const auto& elevationMeters = workspace.elevationMeters;
    const auto& physicalInputs = workspace.physicalInputs;
    auto& routedElevationMeters = workspace.routedElevationMeters;
    auto& lakeWaterDepthMeters = workspace.lakeWaterDepthMeters;

    std::fill(closed.begin(), closed.begin() + nodeCount, std::uint8_t{0U});
    std::fill(floodRank.begin(), floodRank.begin() + nodeCount, std::numeric_limits<std::uint32_t>::max());
    floodOrder.clear();
    openHeap.clear();
    pitQueue.clear();
    constexpr detail::PriorityFloodMinHeapOrder heapOrder{};

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const bool isRowBoundary = rowIndex == 0U || rowIndex + 1U == gridSide;
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const bool isPerimeter = isRowBoundary || columnIndex == 0U || columnIndex + 1U == gridSide;
            const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
            const bool isSubmergedOutlet = nodeInputs.hasSubmergedOceanBaseLevel != 0U &&
                                           elevationMeters[nodeIndex] <= nodeInputs.effectiveBaseLevelMeters;
            if (isPerimeter || nodeInputs.isBoundaryOutlet != 0U || isSubmergedOutlet) {
                closed[nodeIndex] = 1U;
                routedElevationMeters[nodeIndex] = elevationMeters[nodeIndex];
                lakeWaterDepthMeters[nodeIndex] = 0.0f;
                openHeap.push_back(PriorityFloodHeapEntry{
                    .elevationMeters = elevationMeters[nodeIndex],
                    .nodeIndex = nodeIndex,
                });
            }
        }
    }
    std::make_heap(openHeap.begin(), openHeap.end(), heapOrder);

    constexpr std::array<std::int32_t, 8U> neighborColumnOffsets{-1, 0, 1, -1, 1, -1, 0, 1};
    constexpr std::array<std::int32_t, 8U> neighborRowOffsets{-1, -1, -1, 0, 0, 1, 1, 1};
    const auto gridSideSigned = static_cast<std::int32_t>(gridSide);
    std::size_t pitQueueHead = 0U;

    while (pitQueueHead < pitQueue.size() || !openHeap.empty()) {
        std::uint32_t currentNodeIndex = 0U;
        float currentSpillElevation = 0.0f;
        float currentRoutedElevation = 0.0f;
        if (pitQueueHead < pitQueue.size()) {
            const PriorityFloodPitEntry pitEntry = pitQueue[pitQueueHead++];
            currentNodeIndex = pitEntry.nodeIndex;
            currentSpillElevation = pitEntry.spillElevationMeters;
            currentRoutedElevation = pitEntry.routedElevationMeters;
        } else {
            std::pop_heap(openHeap.begin(), openHeap.end(), heapOrder);
            const PriorityFloodHeapEntry heapEntry = openHeap.back();
            openHeap.pop_back();
            currentNodeIndex = heapEntry.nodeIndex;
            currentSpillElevation = heapEntry.elevationMeters;
            currentRoutedElevation = routedElevationMeters[currentNodeIndex];
        }
        floodRank[currentNodeIndex] = static_cast<std::uint32_t>(floodOrder.size());
        floodOrder.push_back(currentNodeIndex);

        const auto currentRow = static_cast<std::int32_t>(currentNodeIndex / gridSide);
        const auto currentColumn =
            static_cast<std::int32_t>(currentNodeIndex - static_cast<std::uint32_t>(currentRow) * gridSide);
        const float nextRoutedFloor =
            std::max(currentRoutedElevation + priorityFloodSpillSlopeIncrementMeters,
                     std::nextafter(currentRoutedElevation, std::numeric_limits<float>::infinity()));

        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const std::int32_t neighborRow = currentRow + neighborRowOffsets[directionIndex];
            const std::int32_t neighborColumn = currentColumn + neighborColumnOffsets[directionIndex];
            if (neighborRow < 0 || neighborRow >= gridSideSigned || neighborColumn < 0 ||
                neighborColumn >= gridSideSigned) {
                continue;
            }
            const std::uint32_t neighborIndex =
                static_cast<std::uint32_t>(neighborRow) * gridSide + static_cast<std::uint32_t>(neighborColumn);
            if (closed[neighborIndex] != 0U) {
                continue;
            }
            closed[neighborIndex] = 1U;
            const float neighborElevation = elevationMeters[neighborIndex];
            if (neighborElevation <= nextRoutedFloor) {
                routedElevationMeters[neighborIndex] = nextRoutedFloor;
                const bool canPondWater = physicalInputs[neighborIndex].hasSurfaceHydrosphere != 0U &&
                                          physicalInputs[neighborIndex].hasSubmergedOceanBaseLevel == 0U;
                lakeWaterDepthMeters[neighborIndex] =
                    canPondWater ? std::max(0.0f, currentSpillElevation - neighborElevation) : 0.0f;
                pitQueue.push_back(PriorityFloodPitEntry{
                    .nodeIndex = neighborIndex,
                    .spillElevationMeters = currentSpillElevation,
                    .routedElevationMeters = nextRoutedFloor,
                });
            } else {
                routedElevationMeters[neighborIndex] = neighborElevation;
                lakeWaterDepthMeters[neighborIndex] = 0.0f;
                openHeap.push_back(PriorityFloodHeapEntry{
                    .elevationMeters = neighborElevation,
                    .nodeIndex = neighborIndex,
                });
                std::push_heap(openHeap.begin(), openHeap.end(), heapOrder);
            }
        }
    }
}

} // namespace derivean::engine::regionalLandscape
