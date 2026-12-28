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

struct PriorityFloodMinimumHeapOrder {
    [[nodiscard]] bool operator()(const PriorityFloodHeapEntry& first,
                                  const PriorityFloodHeapEntry& second) const noexcept {
        if (first.elevationMeters != second.elevationMeters) {
            return first.elevationMeters > second.elevationMeters;
        }
        return first.nodeIndex > second.nodeIndex;
    }
};

struct PriorityFloodPitMinimumHeapOrder {
    [[nodiscard]] bool operator()(const PriorityFloodPitEntry& first,
                                  const PriorityFloodPitEntry& second) const noexcept {
        if (first.routedElevationMeters != second.routedElevationMeters) {
            return first.routedElevationMeters > second.routedElevationMeters;
        }
        return first.nodeIndex > second.nodeIndex;
    }
};

[[nodiscard]] inline float evaluateSymmetricEdgeSlopeJitter(std::uint32_t firstNodeIndex,
                                                            std::uint32_t secondNodeIndex) noexcept {
    const std::uint32_t lowerIndex = std::min(firstNodeIndex, secondNodeIndex);
    const std::uint32_t upperIndex = std::max(firstNodeIndex, secondNodeIndex);
    std::uint64_t hashState = (static_cast<std::uint64_t>(lowerIndex) << 32U) | static_cast<std::uint64_t>(upperIndex);
    hashState = (hashState ^ (hashState >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    hashState = (hashState ^ (hashState >> 27U)) * 0x94D049BB133111EBULL;
    hashState ^= (hashState >> 31U);
    const float unitSample = static_cast<float>(hashState & 0xFFFFU) * (1.0f / 65535.0f);
    return 0.97f + 0.06f * unitSample;
}

} // namespace detail

// Deterministic Priority-Flood Algorithm 2 (Barnes, Lehman & Mulla 2014, Computers & Geosciences 62:117-127,
// DOI 10.1016/j.cageo.2013.04.024) upgraded with a Euclidean octile-distance Dijkstra pit min-heap so diagonal steps
// scale by sqrt(2) rather than Chebyshev L-infinity (eliminating 90-degree Manhattan drainage grooves across pit floors
// while preserving strictly depression-free routedElevationMeters and exact horizontal lakeWaterDepthMeters).
inline void computePriorityFloodRouting(std::uint32_t gridSide, RegionalSolverWorkspace& workspace) {
    const std::uint32_t nodeCount = gridSide * gridSide;
    auto& nodeStates = workspace.priorityFloodClosed;
    auto& floodOrder = workspace.priorityFloodOrder;
    auto& floodRank = workspace.priorityFloodRank;
    auto& openHeap = workspace.priorityFloodOpenHeap;
    auto& pitHeap = workspace.priorityFloodPitQueue;
    const auto& elevationMeters = workspace.elevationMeters;
    const auto& physicalInputs = workspace.physicalInputs;
    auto& routedElevationMeters = workspace.routedElevationMeters;
    auto& lakeWaterDepthMeters = workspace.lakeWaterDepthMeters;

    constexpr std::uint8_t stateUnvisited = 0U;
    constexpr std::uint8_t stateOpenHeap = 1U;
    constexpr std::uint8_t statePitHeap = 2U;
    constexpr std::uint8_t stateFinalized = 3U;

    std::fill(nodeStates.begin(), nodeStates.begin() + nodeCount, stateUnvisited);
    std::fill(floodRank.begin(), floodRank.begin() + nodeCount, std::numeric_limits<std::uint32_t>::max());
    floodOrder.clear();
    openHeap.clear();
    pitHeap.clear();
    constexpr detail::PriorityFloodMinimumHeapOrder openHeapOrder{};
    constexpr detail::PriorityFloodPitMinimumHeapOrder pitHeapOrder{};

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
                nodeStates[nodeIndex] = stateOpenHeap;
                routedElevationMeters[nodeIndex] = elevationMeters[nodeIndex];
                lakeWaterDepthMeters[nodeIndex] = 0.0f;
                openHeap.push_back(PriorityFloodHeapEntry{
                    .elevationMeters = elevationMeters[nodeIndex],
                    .nodeIndex = nodeIndex,
                });
            }
        }
    }
    std::make_heap(openHeap.begin(), openHeap.end(), openHeapOrder);

    constexpr std::array<std::int32_t, 8U> neighborColumnOffsets{-1, 0, 1, -1, 1, -1, 0, 1};
    constexpr std::array<std::int32_t, 8U> neighborRowOffsets{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<float, 8U> neighborStepMultipliers{1.4142135623730951f, 1.0f, 1.4142135623730951f, 1.0f, 1.0f,
                                                            1.4142135623730951f, 1.0f, 1.4142135623730951f};
    const auto gridSideSigned = static_cast<std::int32_t>(gridSide);

    while (!pitHeap.empty() || !openHeap.empty()) {
        std::uint32_t currentNodeIndex = 0U;
        float currentSpillElevation = 0.0f;
        float currentRoutedElevation = 0.0f;
        if (!pitHeap.empty()) {
            std::pop_heap(pitHeap.begin(), pitHeap.end(), pitHeapOrder);
            const PriorityFloodPitEntry pitEntry = pitHeap.back();
            pitHeap.pop_back();
            if (nodeStates[pitEntry.nodeIndex] == stateFinalized) {
                continue;
            }
            currentNodeIndex = pitEntry.nodeIndex;
            currentSpillElevation = pitEntry.spillElevationMeters;
            currentRoutedElevation = pitEntry.routedElevationMeters;
        } else {
            std::pop_heap(openHeap.begin(), openHeap.end(), openHeapOrder);
            const PriorityFloodHeapEntry heapEntry = openHeap.back();
            openHeap.pop_back();
            if (nodeStates[heapEntry.nodeIndex] == stateFinalized) {
                continue;
            }
            currentNodeIndex = heapEntry.nodeIndex;
            currentSpillElevation = heapEntry.elevationMeters;
            currentRoutedElevation = routedElevationMeters[currentNodeIndex];
        }
        nodeStates[currentNodeIndex] = stateFinalized;
        floodRank[currentNodeIndex] = static_cast<std::uint32_t>(floodOrder.size());
        floodOrder.push_back(currentNodeIndex);

        const auto currentRow = static_cast<std::int32_t>(currentNodeIndex / gridSide);
        const auto currentColumn =
            static_cast<std::int32_t>(currentNodeIndex - static_cast<std::uint32_t>(currentRow) * gridSide);
        const float nextRepresentableRoutedElevation =
            std::nextafter(currentRoutedElevation, std::numeric_limits<float>::infinity());

        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const std::int32_t neighborRow = currentRow + neighborRowOffsets[directionIndex];
            const std::int32_t neighborColumn = currentColumn + neighborColumnOffsets[directionIndex];
            if (neighborRow < 0 || neighborRow >= gridSideSigned || neighborColumn < 0 ||
                neighborColumn >= gridSideSigned) {
                continue;
            }
            const std::uint32_t neighborIndex =
                static_cast<std::uint32_t>(neighborRow) * gridSide + static_cast<std::uint32_t>(neighborColumn);
            const std::uint8_t neighborState = nodeStates[neighborIndex];
            if (neighborState == stateFinalized) {
                continue;
            }
            const float euclideanIncrementMeters =
                priorityFloodSpillSlopeIncrementMeters * neighborStepMultipliers[directionIndex] *
                detail::evaluateSymmetricEdgeSlopeJitter(currentNodeIndex, neighborIndex);
            const float candidateRoutedElevation =
                std::max(currentRoutedElevation + euclideanIncrementMeters, nextRepresentableRoutedElevation);
            const float neighborElevation = elevationMeters[neighborIndex];
            if (neighborElevation <= candidateRoutedElevation) {
                if (neighborState != statePitHeap || candidateRoutedElevation < routedElevationMeters[neighborIndex]) {
                    nodeStates[neighborIndex] = statePitHeap;
                    routedElevationMeters[neighborIndex] = candidateRoutedElevation;
                    const bool canPondWater = physicalInputs[neighborIndex].hasSurfaceHydrosphere != 0U &&
                                              physicalInputs[neighborIndex].hasSubmergedOceanBaseLevel == 0U;
                    lakeWaterDepthMeters[neighborIndex] =
                        canPondWater ? std::max(0.0f, currentSpillElevation - neighborElevation) : 0.0f;
                    pitHeap.push_back(PriorityFloodPitEntry{
                        .nodeIndex = neighborIndex,
                        .spillElevationMeters = currentSpillElevation,
                        .routedElevationMeters = candidateRoutedElevation,
                    });
                    std::push_heap(pitHeap.begin(), pitHeap.end(), pitHeapOrder);
                }
            } else if (neighborState == stateUnvisited) {
                nodeStates[neighborIndex] = stateOpenHeap;
                routedElevationMeters[neighborIndex] = neighborElevation;
                lakeWaterDepthMeters[neighborIndex] = 0.0f;
                openHeap.push_back(PriorityFloodHeapEntry{
                    .elevationMeters = neighborElevation,
                    .nodeIndex = neighborIndex,
                });
                std::push_heap(openHeap.begin(), openHeap.end(), openHeapOrder);
            }
        }
    }
}

} // namespace derivean::engine::regionalLandscape
