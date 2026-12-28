#pragma once

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalMesoscaleGridHelpers.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"
#include "mesoscale-incision/schema/SubsurfaceFluidTable.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision::detail {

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
