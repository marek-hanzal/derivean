#include "mesoscale-incision/fn/MesoscaleDrainageRouting.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::mesoscaleIncision {

void accumulateMesoscaleDischarge(const DifferentialIncisionTile& tile, MesoscaleRoutingGraph& routingGraph) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    const double cardinalStepMeters = std::max(tile.nodeSpacingMeters, 1.0);
    const double diagonalStepMeters = cardinalStepMeters * std::sqrt(2.0);
    constexpr std::array<std::int32_t, 8U> rowSteps{-1, -1, -1, 0, 0, 1, 1, 1};
    constexpr std::array<std::int32_t, 8U> columnSteps{-1, 0, 1, -1, 1, -1, 0, 1};

    routingGraph.accumulatedDischargeCubicMetersPerSecond.assign(nodeCount, 0.0);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        double localPrecipitationDischarge = 0.0;
        if (nodeIndex < tile.precipitationRateMetersPerSecond.size()) {
            localPrecipitationDischarge =
                std::max(0.0, tile.precipitationRateMetersPerSecond[nodeIndex]) * cellAreaSquareMeters;
        }
        // Subtract precipitation already infiltrated into the subsurface table so catchment discharge never
        // double-counts recharge plus resurfaced seepage outflow.
        if (nodeIndex < tile.subsurfaceFluidTable.rechargeInputCubicMetersPerSecond.size()) {
            localPrecipitationDischarge =
                std::max(0.0, localPrecipitationDischarge -
                                  tile.subsurfaceFluidTable.rechargeInputCubicMetersPerSecond[nodeIndex]);
        }
        double localDischarge = localPrecipitationDischarge;
        if (nodeIndex < tile.boundaryInflowDischargeCubicMetersPerSecond.size()) {
            localDischarge += std::max(0.0, tile.boundaryInflowDischargeCubicMetersPerSecond[nodeIndex]);
        }
        if (nodeIndex < tile.subsurfaceFluidTable.seepageFaces.size()) {
            localDischarge +=
                std::max(0.0, tile.subsurfaceFluidTable.seepageFaces[nodeIndex].dischargeCubicMetersPerSecond);
        }
        routingGraph.accumulatedDischargeCubicMetersPerSecond[nodeIndex] = localDischarge;
    }

    const double thalwegTransitionDischarge = 24.0 * referenceRunoffDischargeRateMetersPerSecond * cellAreaSquareMeters;
    for (std::size_t reverseStep = routingGraph.priorityFloodOrder.size(); reverseStep > 0U; --reverseStep) {
        const std::uint32_t nodeIndex = routingGraph.priorityFloodOrder[reverseStep - 1U];
        const std::uint32_t primaryReceiver = routingGraph.receiverNodeIndices[nodeIndex];
        const double nodeDischarge = routingGraph.accumulatedDischargeCubicMetersPerSecond[nodeIndex];
        if (primaryReceiver == nodeIndex || !(nodeDischarge > 0.0)) {
            continue;
        }

        const double channelFraction =
            std::clamp(nodeDischarge / std::max(thalwegTransitionDischarge, 1.0e-12), 0.0, 1.0);
        const double focusedShare = channelFraction * channelFraction * (3.0 - 2.0 * channelFraction);
        const double divergentShare = 1.0 - focusedShare;
        routingGraph.accumulatedDischargeCubicMetersPerSecond[primaryReceiver] += focusedShare * nodeDischarge;
        if (!(divergentShare > 1.0e-6)) {
            continue;
        }

        const std::uint32_t rowIndex = nodeIndex / gridSide;
        const std::uint32_t columnIndex = nodeIndex % gridSide;
        const double centerRouted = routingGraph.routedElevationMeters[nodeIndex];
        const std::uint32_t centerRank = routingGraph.priorityFloodRank[nodeIndex];
        std::array<std::uint32_t, 8U> targetNodes{};
        std::array<double, 8U> targetWeights{};
        std::uint32_t targetCount = 0U;
        double weightSum = 0.0;

        for (std::uint32_t directionIndex = 0U; directionIndex < 8U; ++directionIndex) {
            const auto nextRow =
                static_cast<std::uint32_t>(static_cast<std::int32_t>(rowIndex) + rowSteps[directionIndex]);
            const auto nextColumn =
                static_cast<std::uint32_t>(static_cast<std::int32_t>(columnIndex) + columnSteps[directionIndex]);
            const std::uint32_t neighborIndex = nextRow * gridSide + nextColumn;
            if (routingGraph.priorityFloodRank[neighborIndex] >= centerRank) {
                continue;
            }
            const double dropMeters = centerRouted - routingGraph.routedElevationMeters[neighborIndex];
            if (!(dropMeters > 0.0)) {
                continue;
            }
            const bool isDiagonal = rowSteps[directionIndex] != 0 && columnSteps[directionIndex] != 0;
            const double slope = dropMeters / (isDiagonal ? diagonalStepMeters : cardinalStepMeters);
            const double directionalWeight = std::pow(slope, multipleFlowDirectionSlopeExponent);
            targetNodes[targetCount] = neighborIndex;
            targetWeights[targetCount] = directionalWeight;
            weightSum += directionalWeight;
            ++targetCount;
        }

        if (weightSum > 0.0) {
            const double scaleFactor = (divergentShare * nodeDischarge) / weightSum;
            for (std::uint32_t slot = 0U; slot < targetCount; ++slot) {
                routingGraph.accumulatedDischargeCubicMetersPerSecond[targetNodes[slot]] +=
                    targetWeights[slot] * scaleFactor;
            }
        } else {
            routingGraph.accumulatedDischargeCubicMetersPerSecond[primaryReceiver] += divergentShare * nodeDischarge;
        }
    }
}

} // namespace derivean::engine::mesoscaleIncision
