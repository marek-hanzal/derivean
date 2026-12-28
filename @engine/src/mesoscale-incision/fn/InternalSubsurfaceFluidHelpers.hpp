#pragma once

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalMesoscaleGridHelpers.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"
#include "mesoscale-incision/schema/SubsurfaceFluidTable.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision::detail {

// Symmetric upstream-thickness edge transmissivity T_ij = T_ji >= 0 preventing phantom outflow from dry uphill cells
// while guaranteeing exact pairwise flux cancellation Q_{i->j} + Q_{j->i} == 0 across all active interior edges.
[[nodiscard]] inline double evaluateSymmetricEdgeTransmissivity(double firstConductivity, double secondConductivity,
                                                                double firstHeadMeters, double secondHeadMeters,
                                                                double firstThicknessMeters,
                                                                double secondThicknessMeters) noexcept {
    const double sumConductivity = firstConductivity + secondConductivity;
    if (!(sumConductivity > 0.0)) {
        return 0.0;
    }
    const double harmonicConductivity = (2.0 * firstConductivity * secondConductivity) / sumConductivity;
    double upstreamThicknessMeters = 0.5 * (firstThicknessMeters + secondThicknessMeters);
    if (firstHeadMeters > secondHeadMeters) {
        upstreamThicknessMeters = firstThicknessMeters;
    } else if (secondHeadMeters > firstHeadMeters) {
        upstreamThicknessMeters = secondThicknessMeters;
    }
    return harmonicConductivity * std::max(0.0, upstreamThicknessMeters);
}

inline void runRedBlackProjectedOverRelaxationRow(
    std::uint32_t rowIndex, std::uint32_t parityColor, std::uint32_t gridSide, bool useFixedHeadOuterBoundary,
    double relaxationFactor, const PorousPermeabilityField& field, std::span<const double> surfaceElevationMeters,
    std::span<const double> rechargeInputCubicMetersPerSecond, std::span<const double> frozenHeadMeters,
    std::span<const double> frozenThicknessMeters, std::span<double> hydraulicHeadMeters,
    double& outRowMaximumDeltaMeters) noexcept {
    const std::uint32_t rowBaseIndex = rowIndex * gridSide;
    double localMaximumDeltaMeters = 0.0;

    for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
        if (((rowIndex + columnIndex) & 1U) != parityColor) {
            continue;
        }
        const std::uint32_t nodeIndex = rowBaseIndex + columnIndex;
        if (field.activePermeableMask[nodeIndex] == 0U) {
            continue;
        }
        const double baseElevationMeters = field.sealingBaseElevationMeters[nodeIndex];
        const double surfaceMeters = surfaceElevationMeters[nodeIndex];
        if (useFixedHeadOuterBoundary && isGridPerimeterNode(rowIndex, columnIndex, gridSide)) {
            hydraulicHeadMeters[nodeIndex] = baseElevationMeters;
            continue;
        }

        const double nodeConductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex];
        const double nodeFrozenHead = frozenHeadMeters[nodeIndex];
        const double nodeFrozenThickness = frozenThicknessMeters[nodeIndex];
        double activeConductanceSum = 0.0;
        double activeRightHandSide = rechargeInputCubicMetersPerSecond[nodeIndex];
        std::array<double, 4U> outcropConductances{};
        std::array<double, 4U> outcropExitHeadsMeters{};
        std::uint32_t outcropCount = 0U;

        forEachCardinalGridNeighbor(rowIndex, columnIndex, gridSide, [&](std::uint32_t neighborIndex) noexcept {
            if (field.activePermeableMask[neighborIndex] != 0U) {
                const double edgeTransmissivity = evaluateSymmetricEdgeTransmissivity(
                    nodeConductivity, field.effectiveHorizontalConductivityMetersPerSecond[neighborIndex],
                    nodeFrozenHead, frozenHeadMeters[neighborIndex], nodeFrozenThickness,
                    frozenThicknessMeters[neighborIndex]);
                activeConductanceSum += edgeTransmissivity;
                activeRightHandSide += edgeTransmissivity * hydraulicHeadMeters[neighborIndex];
            } else {
                const double outcropExitHeadMeters =
                    std::max(baseElevationMeters, surfaceElevationMeters[neighborIndex]);
                if (outcropExitHeadMeters < surfaceMeters) {
                    const double outcropTransmissivity = nodeConductivity * std::max(0.0, nodeFrozenThickness);
                    if (outcropTransmissivity > 0.0) {
                        outcropConductances[outcropCount] = outcropTransmissivity;
                        outcropExitHeadsMeters[outcropCount] = outcropExitHeadMeters;
                        ++outcropCount;
                    }
                }
            }
        });

        // Exact unilateral Signorini drain solver over <= 4 piecewise-linear breakpoints: iteratively prune any
        // candidate outcrop drain where targetHeadMeters <= outcropExitHeadMeters so dry impermeable walls never
        // inject phantom fluid uphill into cell i.
        std::array<bool, 4U> outcropDrainActive{true, true, true, true};
        double targetHeadMeters = baseElevationMeters;
        for (std::uint32_t prunePass = 0U; prunePass <= outcropCount; ++prunePass) {
            double totalConductance = activeConductanceSum;
            double totalRightHandSide = activeRightHandSide;
            for (std::uint32_t drainIndex = 0U; drainIndex < outcropCount; ++drainIndex) {
                if (outcropDrainActive[drainIndex]) {
                    totalConductance += outcropConductances[drainIndex];
                    totalRightHandSide += outcropConductances[drainIndex] * outcropExitHeadsMeters[drainIndex];
                }
            }
            if (totalConductance > 0.0) {
                targetHeadMeters = totalRightHandSide / totalConductance;
            } else {
                targetHeadMeters =
                    rechargeInputCubicMetersPerSecond[nodeIndex] > 0.0 ? surfaceMeters : baseElevationMeters;
                break;
            }
            bool prunedAnyDrain = false;
            for (std::uint32_t drainIndex = 0U; drainIndex < outcropCount; ++drainIndex) {
                if (outcropDrainActive[drainIndex] && targetHeadMeters <= outcropExitHeadsMeters[drainIndex]) {
                    outcropDrainActive[drainIndex] = false;
                    prunedAnyDrain = true;
                }
            }
            if (!prunedAnyDrain) {
                break;
            }
        }
        const double previousHeadMeters = hydraulicHeadMeters[nodeIndex];
        const double relaxedHeadMeters =
            previousHeadMeters + relaxationFactor * (targetHeadMeters - previousHeadMeters);
        const double clampedHeadMeters = std::clamp(relaxedHeadMeters, baseElevationMeters, surfaceMeters);
        hydraulicHeadMeters[nodeIndex] = clampedHeadMeters;
        localMaximumDeltaMeters = std::max(localMaximumDeltaMeters, std::abs(clampedHeadMeters - previousHeadMeters));
    }
    outRowMaximumDeltaMeters = localMaximumDeltaMeters;
}

inline void finalizeSeepageAndBalanceRow(std::uint32_t rowIndex, std::uint32_t gridSide, bool useFixedHeadOuterBoundary,
                                         const PorousPermeabilityField& field,
                                         std::span<const double> surfaceElevationMeters, SubsurfaceFluidTable& table,
                                         double& outRowMaximumResidual) noexcept {
    const std::uint32_t rowBaseIndex = rowIndex * gridSide;
    double rowMaximumResidual = 0.0;

    for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
        const std::uint32_t nodeIndex = rowBaseIndex + columnIndex;
        table.seepageFaces[nodeIndex] = SeepageFaceDischarge{};
        table.boundaryOutflowCubicMetersPerSecond[nodeIndex] = 0.0;

        if (field.activePermeableMask[nodeIndex] == 0U) {
            table.saturatedThicknessMeters[nodeIndex] = 0.0;
            continue;
        }
        const double baseElevationMeters = field.sealingBaseElevationMeters[nodeIndex];
        const double surfaceMeters = surfaceElevationMeters[nodeIndex];
        const double nodeHeadMeters = table.hydraulicHeadMeters[nodeIndex];
        const double nodeThicknessMeters = std::max(0.0, nodeHeadMeters - baseElevationMeters);
        table.saturatedThicknessMeters[nodeIndex] = nodeThicknessMeters;

        const double nodeConductivity = field.effectiveHorizontalConductivityMetersPerSecond[nodeIndex];
        double netLateralOutflow = 0.0;
        double outcropSeepageOutflow = 0.0;
        std::uint32_t outcropFaceCount = 0U;

        forEachCardinalGridNeighbor(rowIndex, columnIndex, gridSide, [&](std::uint32_t neighborIndex) noexcept {
            if (field.activePermeableMask[neighborIndex] != 0U) {
                const double neighborHeadMeters = table.hydraulicHeadMeters[neighborIndex];
                const double neighborThicknessMeters =
                    std::max(0.0, neighborHeadMeters - field.sealingBaseElevationMeters[neighborIndex]);
                const double edgeTransmissivity = evaluateSymmetricEdgeTransmissivity(
                    nodeConductivity, field.effectiveHorizontalConductivityMetersPerSecond[neighborIndex],
                    nodeHeadMeters, neighborHeadMeters, nodeThicknessMeters, neighborThicknessMeters);
                netLateralOutflow += edgeTransmissivity * (nodeHeadMeters - neighborHeadMeters);
            } else {
                const double outcropExitHeadMeters =
                    std::max(baseElevationMeters, surfaceElevationMeters[neighborIndex]);
                if (outcropExitHeadMeters < surfaceMeters) {
                    const double exitFlux =
                        nodeConductivity * nodeThicknessMeters * std::max(0.0, nodeHeadMeters - outcropExitHeadMeters);
                    outcropSeepageOutflow += exitFlux;
                    if (exitFlux > 0.0) {
                        ++outcropFaceCount;
                    }
                }
            }
        });

        const double rechargeFlux = table.rechargeInputCubicMetersPerSecond[nodeIndex];
        const double remainingBalance = rechargeFlux - netLateralOutflow - outcropSeepageOutflow;
        double surfaceCapSeepage = 0.0;

        if (useFixedHeadOuterBoundary && isGridPerimeterNode(rowIndex, columnIndex, gridSide)) {
            table.boundaryOutflowCubicMetersPerSecond[nodeIndex] = remainingBalance;
        } else if (nodeHeadMeters >= surfaceMeters - 1.0e-7 && remainingBalance > 0.0) {
            surfaceCapSeepage = remainingBalance;
        } else {
            rowMaximumResidual = std::max(rowMaximumResidual, std::abs(remainingBalance));
        }

        const double totalNodeSeepage = outcropSeepageOutflow + surfaceCapSeepage;
        const double normalizedSapping =
            totalNodeSeepage / (totalNodeSeepage + referenceSeepageSappingFluxCubicMetersPerSecond);
        table.seepageFaces[nodeIndex] = SeepageFaceDischarge{
            .dischargeCubicMetersPerSecond = totalNodeSeepage,
            .outcropFaceFraction = static_cast<double>(outcropFaceCount) * 0.25,
            .sappingErodibilityMultiplier =
                1.0 + (maximumSeepageSappingErodibilityBoost - 1.0) * std::clamp(normalizedSapping, 0.0, 1.0),
            .isActiveOutcropSeepage = outcropSeepageOutflow > 1.0e-12,
        };
    }
    outRowMaximumResidual = rowMaximumResidual;
}

} // namespace derivean::engine::mesoscaleIncision::detail
