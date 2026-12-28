#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalLandscape {

// Builds steepest-descent 8-neighbor receivers on routedElevationMeters and an iterative O(N) CSR topological stack
// strictly ordered receivers-before-donors (Braun & Willett 2013, Geomorphology 180-181:170-179; docs/credits.md).
inline void buildEightDirectionReceiverGraphAndTopologicalStack(std::uint32_t gridSide, double nodeSpacingMeters,
                                                                RegionalSolverWorkspace& workspace) {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cardinalSpacing = static_cast<float>(std::max(nodeSpacingMeters, 1.0));
    const float diagonalSpacing = cardinalSpacing * 1.4142135623730951f;
    const float inverseCardinal = 1.0f / cardinalSpacing;
    const float inverseDiagonal = 1.0f / diagonalSpacing;

    constexpr std::array<std::int32_t, 8U> neighborColumnOffsets{-1, 0, 1, -1, 1, -1, 0, 1};
    constexpr std::array<std::int32_t, 8U> neighborRowOffsets{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<bool, 8U> isDiagonalDirection{true, false, true, false, false, true, false, true};

    auto& receivers = workspace.receiverNodeIndices;
    auto& receiverDistances = workspace.receiverDistanceMeters;
    auto& donorCounts = workspace.donorCounts;
    const auto& routedElevation = workspace.routedElevationMeters;
    const auto& elevation = workspace.elevationMeters;
    const auto& physicalInputs = workspace.physicalInputs;

    std::fill(donorCounts.begin(), donorCounts.begin() + nodeCount, 0U);

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const bool isRowBoundary = rowIndex == 0U || rowIndex + 1U == gridSide;
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
            const bool isOutlet = isRowBoundary || columnIndex == 0U || columnIndex + 1U == gridSide ||
                                  nodeInputs.isBoundaryOutlet != 0U ||
                                  (nodeInputs.hasSubmergedOceanBaseLevel != 0U &&
                                   elevation[nodeIndex] <= nodeInputs.effectiveBaseLevelMeters);
            if (isOutlet) {
                receivers[nodeIndex] = nodeIndex;
                receiverDistances[nodeIndex] = cardinalSpacing;
                continue;
            }
            const float centerRoutedElevation = routedElevation[nodeIndex];
            std::uint32_t bestReceiver = nodeIndex;
            float bestSlope = 0.0f;
            float bestDistance = cardinalSpacing;
            const std::uint32_t directionStart = (nodeIndex * 3U) & 7U;
            for (std::uint32_t directionOffset = 0U; directionOffset < 8U; ++directionOffset) {
                const std::uint32_t directionIndex = (directionStart + directionOffset) & 7U;
                const auto neighborRow = static_cast<std::uint32_t>(static_cast<std::int32_t>(rowIndex) +
                                                                    neighborRowOffsets[directionIndex]);
                const auto neighborColumn = static_cast<std::uint32_t>(static_cast<std::int32_t>(columnIndex) +
                                                                       neighborColumnOffsets[directionIndex]);
                const std::uint32_t neighborIndex = neighborRow * gridSide + neighborColumn;
                const float dropMeters = centerRoutedElevation - routedElevation[neighborIndex];
                if (!(dropMeters > 0.0f)) {
                    continue;
                }
                const float slope =
                    dropMeters * (isDiagonalDirection[directionIndex] ? inverseDiagonal : inverseCardinal);
                if (slope > bestSlope) {
                    bestSlope = slope;
                    bestReceiver = neighborIndex;
                    bestDistance = isDiagonalDirection[directionIndex] ? diagonalSpacing : cardinalSpacing;
                }
            }
            receivers[nodeIndex] = bestReceiver;
            receiverDistances[nodeIndex] = bestDistance;
            if (bestReceiver != nodeIndex) {
                ++donorCounts[bestReceiver];
            }
        }
    }

    auto& donorOffsets = workspace.donorOffsets;
    auto& donorWriteCursors = workspace.donorWriteCursors;
    auto& donorIndices = workspace.donorNodeIndices;
    std::uint32_t runningOffset = 0U;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        donorOffsets[nodeIndex] = runningOffset;
        donorWriteCursors[nodeIndex] = runningOffset;
        runningOffset += donorCounts[nodeIndex];
    }
    donorOffsets[nodeCount] = runningOffset;

    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const std::uint32_t receiverIndex = receivers[nodeIndex];
        if (receiverIndex != nodeIndex) {
            donorIndices[donorWriteCursors[receiverIndex]++] = nodeIndex;
        }
    }

    auto& topologicalStack = workspace.topologicalStack;
    auto& traversalStack = workspace.traversalStack;
    topologicalStack.clear();
    traversalStack.clear();
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (receivers[nodeIndex] != nodeIndex) {
            continue;
        }
        traversalStack.push_back(nodeIndex);
        while (!traversalStack.empty()) {
            const std::uint32_t currentNode = traversalStack.back();
            traversalStack.pop_back();
            topologicalStack.push_back(currentNode);
            const std::uint32_t donorEnd = donorOffsets[currentNode + 1U];
            for (std::uint32_t donorSlot = donorOffsets[currentNode]; donorSlot < donorEnd; ++donorSlot) {
                traversalStack.push_back(donorIndices[donorSlot]);
            }
        }
    }
}

// Accumulates effective climate-weighted runoff area and geometric catchment area downstream in strict O(N) using
// Freeman (1991) Multiple-Flow-Direction (p = 1.25) along reverse Priority-Flood pop order to eliminate single-axis D8
// hillslope scratch lines while guaranteeing exact downstream DAG discharge conservation (Freeman 1991;
// docs/credits.md).
inline void accumulateRegionalDrainageDischarge(std::uint32_t gridSide, double nodeSpacingMeters,
                                                RegionalSolverWorkspace& workspace) noexcept {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cellAreaSquareMeters = static_cast<float>(nodeSpacingMeters * nodeSpacingMeters);
    const float cardinalSpacing = static_cast<float>(std::max(nodeSpacingMeters, 1.0));
    const float inverseCardinal = 1.0f / cardinalSpacing;
    const float inverseDiagonal = inverseCardinal * 0.7071067811865475f;

    auto& effectiveArea = workspace.effectiveDrainageAreaSquareMeters;
    auto& geometricArea = workspace.geometricDrainageAreaSquareMeters;
    const auto& physicalInputs = workspace.physicalInputs;
    const auto& elevation = workspace.elevationMeters;
    const auto& routedElevation = workspace.routedElevationMeters;
    const auto& lakeWaterDepth = workspace.lakeWaterDepthMeters;
    const auto& receivers = workspace.receiverNodeIndices;
    const auto& receiverDistances = workspace.receiverDistanceMeters;
    const auto& floodOrder = workspace.priorityFloodOrder;
    const auto& floodRank = workspace.priorityFloodRank;

    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const RegionalNodePhysicalInputs& nodeInputs = physicalInputs[nodeIndex];
        effectiveArea[nodeIndex] =
            cellAreaSquareMeters * nodeInputs.localRunoffWeight + nodeInputs.externalInflowAreaSquareMeters;
        geometricArea[nodeIndex] = cellAreaSquareMeters + nodeInputs.externalInflowAreaSquareMeters;
    }

    if (floodOrder.size() != nodeCount) {
        const auto& stack = workspace.topologicalStack;
        for (std::size_t reverseIndex = stack.size(); reverseIndex > 0U; --reverseIndex) {
            const std::uint32_t nodeIndex = stack[reverseIndex - 1U];
            const std::uint32_t receiverIndex = receivers[nodeIndex];
            if (receiverIndex != nodeIndex) {
                effectiveArea[receiverIndex] += effectiveArea[nodeIndex];
                geometricArea[receiverIndex] += geometricArea[nodeIndex];
            }
        }
        return;
    }

    constexpr std::array<std::int32_t, 8U> neighborColumnOffsets{-1, 0, 1, -1, 1, -1, 0, 1};
    constexpr std::array<std::int32_t, 8U> neighborRowOffsets{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<bool, 8U> isDiagonalDirection{true, false, true, false, false, true, false, true};
    const float concentrationLowerArea = 8.0f * cellAreaSquareMeters;
    const float concentrationUpperArea = 64.0f * cellAreaSquareMeters;
    const float inverseConcentrationSpan = 1.0f / std::max(concentrationUpperArea - concentrationLowerArea, 1.0f);

    for (std::size_t reverseIndex = floodOrder.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t nodeIndex = floodOrder[reverseIndex - 1U];
        const std::uint32_t primaryReceiver = receivers[nodeIndex];
        if (primaryReceiver == nodeIndex) {
            continue;
        }
        const float nodeEffectiveArea = effectiveArea[nodeIndex];
        const float nodeGeometricArea = geometricArea[nodeIndex];
        if (!(nodeEffectiveArea > 0.0f) && !(nodeGeometricArea > 0.0f)) {
            continue;
        }
        // Smooth C^1 transition from divergent MFD to concentrated thalweg routing, gated on genuine pre-flood bed
        // gradient so synthetic 1e-3 m Priority-Flood flat cones stay divergent and never carve 1-pixel grooves.
        const float normalizedConcentration =
            std::clamp((nodeGeometricArea - concentrationLowerArea) * inverseConcentrationSpan, 0.0f, 1.0f);
        const float rawBedSlope = std::max(0.0f, elevation[nodeIndex] - elevation[primaryReceiver]) /
                                  std::max(receiverDistances[nodeIndex], 1.0f);
        const float clampedSlope = std::clamp((rawBedSlope - 2.0e-5f) / 2.3e-4f, 0.0f, 1.0f);
        const float bedSlopeGate =
            lakeWaterDepth[nodeIndex] > 0.0f ? 0.0f : (clampedSlope * clampedSlope * (3.0f - 2.0f * clampedSlope));
        const float thalwegShare =
            normalizedConcentration * normalizedConcentration * (3.0f - 2.0f * normalizedConcentration) * bedSlopeGate;
        const float multipleFlowDirectionShare = 1.0f - thalwegShare;
        if (thalwegShare > 0.0f) {
            effectiveArea[primaryReceiver] += thalwegShare * nodeEffectiveArea;
            geometricArea[primaryReceiver] += thalwegShare * nodeGeometricArea;
        }
        if (!(multipleFlowDirectionShare > 1.0e-5f)) {
            continue;
        }
        const std::uint32_t rowIndex = nodeIndex / gridSide;
        const std::uint32_t columnIndex = nodeIndex - rowIndex * gridSide;
        const float centerElevation = routedElevation[nodeIndex];
        const std::uint32_t centerRank = floodRank[nodeIndex];

        std::array<std::uint32_t, 8U> downslopeNeighbors{};
        std::array<float, 8U> downslopeWeights{};
        std::uint32_t downslopeCount = 0U;
        float weightSum = 0.0f;
        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const auto neighborRow =
                static_cast<std::uint32_t>(static_cast<std::int32_t>(rowIndex) + neighborRowOffsets[directionIndex]);
            const auto neighborColumn = static_cast<std::uint32_t>(static_cast<std::int32_t>(columnIndex) +
                                                                   neighborColumnOffsets[directionIndex]);
            const std::uint32_t neighborIndex = neighborRow * gridSide + neighborColumn;
            if (floodRank[neighborIndex] >= centerRank) {
                continue;
            }
            const float dropMeters = centerElevation - routedElevation[neighborIndex];
            if (!(dropMeters > 0.0f)) {
                continue;
            }
            const float slope = dropMeters * (isDiagonalDirection[directionIndex] ? inverseDiagonal : inverseCardinal);
            const float weight = slope * std::sqrt(std::sqrt(slope)); // Freeman (1991) MFD p = 1.25
            downslopeNeighbors[downslopeCount] = neighborIndex;
            downslopeWeights[downslopeCount] = weight;
            weightSum += weight;
            ++downslopeCount;
        }

        if (weightSum > 0.0f) {
            const float scaleEffective = (multipleFlowDirectionShare * nodeEffectiveArea) / weightSum;
            const float scaleGeometric = (multipleFlowDirectionShare * nodeGeometricArea) / weightSum;
            for (std::uint32_t slot = 0U; slot < downslopeCount; ++slot) {
                const float weight = downslopeWeights[slot];
                const std::uint32_t neighborIndex = downslopeNeighbors[slot];
                effectiveArea[neighborIndex] += weight * scaleEffective;
                geometricArea[neighborIndex] += weight * scaleGeometric;
            }
        } else {
            effectiveArea[primaryReceiver] += multipleFlowDirectionShare * nodeEffectiveArea;
            geometricArea[primaryReceiver] += multipleFlowDirectionShare * nodeGeometricArea;
        }
    }
}

} // namespace derivean::engine::regionalLandscape
