#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalSolverWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalLandscape {
namespace detail {

inline constexpr std::array<bool, 8U> drainageIsDiagonalDirection{true, false, true, false, false, true, false, true};

[[nodiscard]] inline std::array<std::int32_t, 8U> buildDrainageNeighborOffsets(std::uint32_t gridSide) noexcept {
    const auto stride = static_cast<std::int32_t>(gridSide);
    return {-stride - 1, -stride, -stride + 1, -1, 1, stride - 1, stride, stride + 1};
}

[[nodiscard]] inline float evaluateDrainageSmoothStep(float edgeZero, float edgeOne, float value) noexcept {
    const float clamped = branchlessMath::clampBranchlessFloat(
        (value - edgeZero) / branchlessMath::maximumBranchlessFloat(edgeOne - edgeZero, 1.0e-12f), 0.0f, 1.0f);
    return clamped * clamped * (3.0f - 2.0f * clamped);
}

} // namespace detail

// Builds steepest-descent 8-neighbor receivers on routedElevationMeters and an iterative O(N) CSR topological stack
// strictly ordered receivers-before-donors (Braun & Willett 2013, Geomorphology 180-181:170-179; docs/credits.md).
inline void buildEightDirectionReceiverGraphAndTopologicalStack(std::uint32_t gridSide, double nodeSpacingMeters,
                                                                RegionalSolverWorkspace& workspace) {
    const std::uint32_t nodeCount = gridSide * gridSide;
    const float cardinalSpacing = static_cast<float>(std::max(nodeSpacingMeters, 1.0));
    const float diagonalSpacing = cardinalSpacing * 1.4142135623730951f;
    const float inverseCardinal = 1.0f / cardinalSpacing;
    const float inverseDiagonal = 1.0f / diagonalSpacing;
    const std::array<float, 8U> inverseDirectionSpacing{inverseDiagonal, inverseCardinal, inverseDiagonal,
                                                        inverseCardinal, inverseCardinal, inverseDiagonal,
                                                        inverseCardinal, inverseDiagonal};
    const std::array<float, 8U> directionSpacing{diagonalSpacing, cardinalSpacing, diagonalSpacing, cardinalSpacing,
                                                 cardinalSpacing, diagonalSpacing, cardinalSpacing, diagonalSpacing};
    const auto neighborOffsets = detail::buildDrainageNeighborOffsets(gridSide);

    auto& receivers = workspace.receiverNodeIndices;
    auto& receiverDistances = workspace.receiverDistanceMeters;
    auto& donorCounts = workspace.donorCounts;
    const auto& routedElevation = workspace.routedElevationMeters;
    std::fill(donorCounts.begin(), donorCounts.begin() + nodeCount, 0U);

    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const bool isRowBoundary = rowIndex == 0U || rowIndex + 1U == gridSide;
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const RegionalNodePhysicalInputs& nodeInputs = workspace.physicalInputs[nodeIndex];
            const bool isOutlet = isRowBoundary || columnIndex == 0U || columnIndex + 1U == gridSide ||
                                  nodeInputs.isBoundaryOutlet != 0U ||
                                  (nodeInputs.hasSubmergedOceanBaseLevel != 0U &&
                                   workspace.elevationMeters[nodeIndex] <= nodeInputs.effectiveBaseLevelMeters);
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
                const auto neighborIndex =
                    static_cast<std::uint32_t>(static_cast<std::int32_t>(nodeIndex) + neighborOffsets[directionIndex]);
                const float dropMeters = centerRoutedElevation - routedElevation[neighborIndex];
                const float slope = dropMeters * inverseDirectionSpacing[directionIndex];
                const bool beatsBestSlope = slope > bestSlope;
                bestSlope = branchlessMath::selectBranchlessFloat(beatsBestSlope, slope, bestSlope);
                bestReceiver = branchlessMath::selectBranchlessUint32(beatsBestSlope, neighborIndex, bestReceiver);
                bestDistance = branchlessMath::selectBranchlessFloat(beatsBestSlope, directionSpacing[directionIndex],
                                                                     bestDistance);
            }
            receivers[nodeIndex] = bestReceiver;
            receiverDistances[nodeIndex] = bestDistance;
            if (bestReceiver != nodeIndex) {
                ++donorCounts[bestReceiver];
            }
        }
    }

    std::uint32_t runningOffset = 0U;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        workspace.donorOffsets[nodeIndex] = runningOffset;
        workspace.donorWriteCursors[nodeIndex] = runningOffset;
        runningOffset += donorCounts[nodeIndex];
    }
    workspace.donorOffsets[nodeCount] = runningOffset;
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const std::uint32_t receiverIndex = receivers[nodeIndex];
        if (receiverIndex != nodeIndex) {
            workspace.donorNodeIndices[workspace.donorWriteCursors[receiverIndex]++] = nodeIndex;
        }
    }

    workspace.topologicalStack.clear();
    workspace.traversalStack.clear();
    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (receivers[nodeIndex] != nodeIndex) {
            continue;
        }
        workspace.traversalStack.push_back(nodeIndex);
        while (!workspace.traversalStack.empty()) {
            const std::uint32_t currentNode = workspace.traversalStack.back();
            workspace.traversalStack.pop_back();
            workspace.topologicalStack.push_back(currentNode);
            const std::uint32_t donorEnd = workspace.donorOffsets[currentNode + 1U];
            for (std::uint32_t donorSlot = workspace.donorOffsets[currentNode]; donorSlot < donorEnd; ++donorSlot) {
                workspace.traversalStack.push_back(workspace.donorNodeIndices[donorSlot]);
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
    const auto& elevation = workspace.elevationMeters;
    const auto& routedElevation = workspace.routedElevationMeters;
    const auto& receivers = workspace.receiverNodeIndices;
    const auto& floodOrder = workspace.priorityFloodOrder;
    const auto& floodRank = workspace.priorityFloodRank;

    for (std::uint32_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const RegionalNodePhysicalInputs& nodeInputs = workspace.physicalInputs[nodeIndex];
        effectiveArea[nodeIndex] =
            cellAreaSquareMeters * nodeInputs.localRunoffWeight + nodeInputs.externalInflowAreaSquareMeters;
        geometricArea[nodeIndex] = cellAreaSquareMeters + nodeInputs.externalInflowAreaSquareMeters;
    }

    if (floodOrder.size() != nodeCount) {
        for (std::size_t reverseIndex = workspace.topologicalStack.size(); reverseIndex > 0U; --reverseIndex) {
            const std::uint32_t nodeIndex = workspace.topologicalStack[reverseIndex - 1U];
            const std::uint32_t receiverIndex = receivers[nodeIndex];
            if (receiverIndex != nodeIndex) {
                effectiveArea[receiverIndex] += effectiveArea[nodeIndex];
                geometricArea[receiverIndex] += geometricArea[nodeIndex];
            }
        }
        return;
    }

    const float concentrationLowerArea = 8.0f * cellAreaSquareMeters;
    const float concentrationUpperArea = 64.0f * cellAreaSquareMeters;
    const auto gridSideSigned = static_cast<std::int32_t>(gridSide);
    const auto neighborOffsets = detail::buildDrainageNeighborOffsets(gridSide);

    for (std::size_t reverseIndex = floodOrder.size(); reverseIndex > 0U; --reverseIndex) {
        const std::uint32_t nodeIndex = floodOrder[reverseIndex - 1U];
        const std::uint32_t primaryReceiver = receivers[nodeIndex];
        const float nodeEffectiveArea = effectiveArea[nodeIndex];
        const float nodeGeometricArea = geometricArea[nodeIndex];
        if (primaryReceiver == nodeIndex || (!(nodeEffectiveArea > 0.0f) && !(nodeGeometricArea > 0.0f))) {
            continue;
        }
        const std::uint32_t rowIndex = nodeIndex / gridSide;
        const std::uint32_t columnIndex = nodeIndex - rowIndex * gridSide;
        // Gate thalweg concentration on pre-flood bed gradient AND lateral valley concavity (orthogonal cross-slope
        // neighbors (-dy, +dx) and (+dy, -dx)) so planar sheet-flow facets stay in Freeman MFD without N-S pinstripes.
        float valleyConcavityGate = 0.0f;
        if (rowIndex > 0U && rowIndex + 1U < gridSide && columnIndex > 0U && columnIndex + 1U < gridSide) {
            const std::int32_t receiverRow = static_cast<std::int32_t>(primaryReceiver / gridSide);
            const std::int32_t receiverColumn =
                static_cast<std::int32_t>(primaryReceiver) - receiverRow * gridSideSigned;
            const std::int32_t crossOffset = (receiverRow - static_cast<std::int32_t>(rowIndex)) -
                                             (receiverColumn - static_cast<std::int32_t>(columnIndex)) * gridSideSigned;
            const float transverseValleyDepthMeters =
                0.5f * (elevation[static_cast<std::uint32_t>(static_cast<std::int32_t>(nodeIndex) + crossOffset)] +
                        elevation[static_cast<std::uint32_t>(static_cast<std::int32_t>(nodeIndex) - crossOffset)]) -
                elevation[nodeIndex];
            valleyConcavityGate = detail::evaluateDrainageSmoothStep(0.5f, 6.0f, transverseValleyDepthMeters);
        }
        const float rawBedSlope = std::max(0.0f, elevation[nodeIndex] - elevation[primaryReceiver]) /
                                  std::max(workspace.receiverDistanceMeters[nodeIndex], 1.0f);
        const float bedSlopeGate = workspace.lakeWaterDepthMeters[nodeIndex] > 0.0f
                                       ? 0.0f
                                       : detail::evaluateDrainageSmoothStep(2.0e-5f, 2.5e-4f, rawBedSlope);
        const float thalwegShare =
            detail::evaluateDrainageSmoothStep(concentrationLowerArea, concentrationUpperArea, nodeGeometricArea) *
            bedSlopeGate * valleyConcavityGate;
        const float multipleFlowDirectionShare = 1.0f - thalwegShare;
        if (thalwegShare > 0.0f) {
            effectiveArea[primaryReceiver] += thalwegShare * nodeEffectiveArea;
            geometricArea[primaryReceiver] += thalwegShare * nodeGeometricArea;
        }
        if (!(multipleFlowDirectionShare > 1.0e-5f)) {
            continue;
        }
        const float centerElevation = routedElevation[nodeIndex];
        const std::uint32_t centerRank = floodRank[nodeIndex];

        std::array<std::uint32_t, 8U> downslopeNeighbors{};
        std::array<float, 8U> downslopeWeights{};
        std::uint32_t downslopeCount = 0U;
        float weightSum = 0.0f;
        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const auto neighborIndex =
                static_cast<std::uint32_t>(static_cast<std::int32_t>(nodeIndex) + neighborOffsets[directionIndex]);
            if (floodRank[neighborIndex] >= centerRank) {
                continue;
            }
            const float dropMeters = centerElevation - routedElevation[neighborIndex];
            if (!(dropMeters > 0.0f)) {
                continue;
            }
            const float slope =
                dropMeters * (detail::drainageIsDiagonalDirection[directionIndex] ? inverseDiagonal : inverseCardinal);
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
                effectiveArea[downslopeNeighbors[slot]] += downslopeWeights[slot] * scaleEffective;
                geometricArea[downslopeNeighbors[slot]] += downslopeWeights[slot] * scaleGeometric;
            }
        } else {
            effectiveArea[primaryReceiver] += multipleFlowDirectionShare * nodeEffectiveArea;
            geometricArea[primaryReceiver] += multipleFlowDirectionShare * nodeGeometricArea;
        }
    }
}

} // namespace derivean::engine::regionalLandscape
