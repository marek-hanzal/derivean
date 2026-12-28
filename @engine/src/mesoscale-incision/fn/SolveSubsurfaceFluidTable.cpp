#include "mesoscale-incision/fn/SolveSubsurfaceFluidTable.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

void solveSubsurfaceFluidTable(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    SubsurfaceFluidTable& table = tile.subsurfaceFluidTable;
    const PorousPermeabilityField& field = tile.permeabilityField;

    table.gridSide = gridSide;
    table.hydraulicHeadMeters.resize(nodeCount);
    table.saturatedThicknessMeters.assign(nodeCount, 0.0);
    table.rechargeInputCubicMetersPerSecond.assign(nodeCount, 0.0);
    table.boundaryOutflowCubicMetersPerSecond.assign(nodeCount, 0.0);
    table.seepageFaces.assign(nodeCount, SeepageFaceDischarge{});
    table.convergedOuterIterations = 0U;

    if (gridSide == 0U || field.activePermeableMask.size() != nodeCount) {
        return;
    }

    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    const double infiltrationFraction = std::clamp(parameters.rechargeInfiltrationFraction, 0.0, 1.0);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const double baseElevationMeters = field.sealingBaseElevationMeters[nodeIndex];
        const double surfaceMeters = tile.surfaceElevationMeters[nodeIndex];
        if (field.activePermeableMask[nodeIndex] != 0U) {
            const double precipitationMetersPerSecond =
                nodeIndex < tile.precipitationRateMetersPerSecond.size()
                    ? std::max(0.0, tile.precipitationRateMetersPerSecond[nodeIndex])
                    : 0.0;
            table.rechargeInputCubicMetersPerSecond[nodeIndex] =
                precipitationMetersPerSecond * infiltrationFraction * cellAreaSquareMeters;
            table.hydraulicHeadMeters[nodeIndex] =
                std::clamp(baseElevationMeters + std::min(0.25 * field.permeableThicknessMeters[nodeIndex], 2.0),
                           baseElevationMeters, surfaceMeters);
        } else {
            table.hydraulicHeadMeters[nodeIndex] = surfaceMeters;
        }
    }

    table.totalRechargeCubicMetersPerSecond =
        detail::computeCompensatedExactSum(table.rechargeInputCubicMetersPerSecond);
    if (!(table.totalRechargeCubicMetersPerSecond > 0.0)) {
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            table.hydraulicHeadMeters[nodeIndex] = field.sealingBaseElevationMeters[nodeIndex];
        }
        table.totalSeepageCubicMetersPerSecond = 0.0;
        table.totalBoundaryOutflowCubicMetersPerSecond = 0.0;
        table.maximumNodeResidualCubicMetersPerSecond = 0.0;
        table.relativeMassBalanceError = 0.0;
        return;
    }

    std::vector<double> frozenHeadMeters(nodeCount, 0.0);
    std::vector<double> frozenThicknessMeters(nodeCount, 0.0);
    std::vector<double> rowDeltas(gridSide, 0.0);

    const auto dispatchRows = [&](auto&& rowOperation) {
        if (parameters.workQueue != nullptr && parameters.workQueue->threadCount() > 1U) {
            parameters.workQueue->runBatch(gridSide, [&](std::size_t rowIndex) {
                rowOperation(static_cast<std::uint32_t>(rowIndex));
            });
        } else {
            for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
                rowOperation(rowIndex);
            }
        }
    };

    constexpr std::uint32_t maximumOuterIterations = maximumSubsurfaceOuterPicardIterations * 2U;
    constexpr std::uint32_t innerSweepsPerOuter = subsurfaceInnerRelaxationSweepsPerPicard * 2U;

    for (std::uint32_t outerIteration = 0U; outerIteration < maximumOuterIterations; ++outerIteration) {
        const double warmupFloorMeters = outerIteration < 3U ? 1.0e-3 : 0.0;
        double maximumThicknessMismatchMeters = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            frozenHeadMeters[nodeIndex] = table.hydraulicHeadMeters[nodeIndex];
            const double rawThicknessMeters =
                std::max(0.0, frozenHeadMeters[nodeIndex] - field.sealingBaseElevationMeters[nodeIndex]);
            const double targetThicknessMeters =
                field.activePermeableMask[nodeIndex] != 0U ? std::max(rawThicknessMeters, warmupFloorMeters) : 0.0;
            const double updatedThicknessMeters =
                (outerIteration == 0U || outerIteration + 8U >= maximumOuterIterations)
                    ? targetThicknessMeters
                    : (0.5 * frozenThicknessMeters[nodeIndex] + 0.5 * targetThicknessMeters);
            maximumThicknessMismatchMeters =
                std::max(maximumThicknessMismatchMeters, std::abs(updatedThicknessMeters - rawThicknessMeters));
            frozenThicknessMeters[nodeIndex] = updatedThicknessMeters;
        }

        for (std::uint32_t sweepIndex = 0U; sweepIndex < innerSweepsPerOuter; ++sweepIndex) {
            double sweepMaximumDeltaMeters = 0.0;
            for (std::uint32_t parityColor = 0U; parityColor < 2U; ++parityColor) {
                dispatchRows([&](std::uint32_t rowIndex) noexcept {
                    detail::runRedBlackProjectedOverRelaxationRow(
                        rowIndex, parityColor, gridSide, parameters.useFixedHeadOuterBoundary,
                        subsurfaceSuccessiveOverRelaxationFactor, field, tile.surfaceElevationMeters,
                        table.rechargeInputCubicMetersPerSecond, frozenHeadMeters, frozenThicknessMeters,
                        table.hydraulicHeadMeters, rowDeltas[rowIndex]);
                });
                for (const double rowDelta : rowDeltas) {
                    sweepMaximumDeltaMeters = std::max(sweepMaximumDeltaMeters, rowDelta);
                }
            }
            if (sweepMaximumDeltaMeters < minimumFluidHeadConvergenceToleranceMeters) {
                break;
            }
        }

        double maximumPicardHeadChangeMeters = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            maximumPicardHeadChangeMeters =
                std::max(maximumPicardHeadChangeMeters,
                         std::abs(table.hydraulicHeadMeters[nodeIndex] - frozenHeadMeters[nodeIndex]));
        }
        table.convergedOuterIterations = outerIteration + 1U;
        if (outerIteration >= 4U && maximumPicardHeadChangeMeters < minimumFluidHeadConvergenceToleranceMeters &&
            maximumThicknessMismatchMeters < minimumFluidHeadConvergenceToleranceMeters) {
            break;
        }
    }

    std::vector<double> rowResiduals(gridSide, 0.0);
    dispatchRows([&](std::uint32_t rowIndex) noexcept {
        detail::finalizeSeepageAndBalanceRow(rowIndex, gridSide, parameters.useFixedHeadOuterBoundary, field,
                                             tile.surfaceElevationMeters, table, rowResiduals[rowIndex]);
    });

    std::vector<double> seepageDischarges(nodeCount, 0.0);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        seepageDischarges[nodeIndex] = table.seepageFaces[nodeIndex].dischargeCubicMetersPerSecond;
    }
    table.totalSeepageCubicMetersPerSecond = detail::computeCompensatedExactSum(seepageDischarges);
    table.totalBoundaryOutflowCubicMetersPerSecond =
        detail::computeCompensatedExactSum(table.boundaryOutflowCubicMetersPerSecond);
    table.maximumNodeResidualCubicMetersPerSecond = 0.0;
    for (const double residual : rowResiduals) {
        table.maximumNodeResidualCubicMetersPerSecond =
            std::max(table.maximumNodeResidualCubicMetersPerSecond, residual);
    }
    const double totalOutflow = table.totalSeepageCubicMetersPerSecond + table.totalBoundaryOutflowCubicMetersPerSecond;
    table.relativeMassBalanceError = std::abs(table.totalRechargeCubicMetersPerSecond - totalOutflow) /
                                     std::max(table.totalRechargeCubicMetersPerSecond, 1.0e-18);
}

} // namespace derivean::engine::mesoscaleIncision
