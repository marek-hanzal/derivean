#include "stratified-daytime-coupling/fn/InternalSurfaceInfiltrationStage.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiSpanAirIntervalHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalPorousSurfaceExchangeHelpers.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

void applySurfaceFlowInfiltrationAndBankImbibition(StratifiedMatterVolume& volume,
                                                   const StratifiedContinuumMaterialCatalog& catalog,
                                                   CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                                   const PorousSurfaceCouplingParameters& parameters,
                                                   double stepDeltaSeconds, core::WorkQueue* workQueue,
                                                   CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                                   PorousSurfaceCouplingDiagnostics& diagnosticsInOut) {
    if (surfaceFlowTarget == nullptr || !surfaceFlowTarget->isValid() ||
        surfaceFlowTarget->carrierFluidPropertyRowIndex >= maximumCarrierFluidRows ||
        (!parameters.enableSurfaceFlowInfiltration && !parameters.enableLateralBankImbibition)) {
        return;
    }

    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t flowCellCount = surfaceFlowTarget->state->cells.size();
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const std::uint32_t flowFluidRowIndex = surfaceFlowTarget->carrierFluidPropertyRowIndex;
    const auto& flowFluidRow = resolveCarrierFluidRow(catalog, flowFluidRowIndex);
    const double flowFluidDensity = std::max(flowFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    std::vector<ColumnSurfaceInfiltrationRequest> topRequests(columnCount);
    auto& daytimeWorkspace = acquireDaytimeCouplingWorkspace();
    daytimeWorkspace.bankRequests.resetForColumns(columnCount);
    const std::size_t chunkCount = daytimeWorkspace.bankRequests.activeChunkCount;

    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        auto& chunkBankRequests = daytimeWorkspace.bankRequests.chunkEvents[chunkIndex];
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            if (beginOffset >= endOffset) {
                continue;
            }
            const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
            const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);

            if (parameters.enableSurfaceFlowInfiltration) {
                if (const auto mappedCell =
                        mapStratifiedColumnToSurfaceFlowCellIndex(volume, eastIndex, northIndex, *surfaceFlowTarget)) {
                    const auto& flowCell = surfaceFlowTarget->state->cells[*mappedCell];
                    if (flowCell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                        const std::span<const StratifiedColumnSpan> columnSpans(volume.spans.data() + beginOffset,
                                                                                endOffset - beginOffset);
                        const auto activeBed = resolveColumnClosestAirInterval(columnSpans, volume.basalElevationMeters,
                                                                               flowCell.bedElevationMeters);
                        if (activeBed.hasFloorSpan) {
                            const std::size_t targetSpanIndex = beginOffset + activeBed.floorSpanLocalIndex;
                            const double capacityPerArea =
                                computeTopInfiltrationCapacityMassPerAreaKilogramsPerSquareMeter(
                                    volume.spans[targetSpanIndex], flowCell.mobileDepthMeters, flowFluidRowIndex,
                                    stepDeltaSeconds, catalog);
                            if (capacityPerArea > 0.0) {
                                topRequests[columnIndex] = ColumnSurfaceInfiltrationRequest{
                                    .hasSurfaceFlowRequest = true,
                                    .sourceFlowCellIndex = *mappedCell,
                                    .targetSpanIndex = targetSpanIndex,
                                    .requestedFluidMassKilograms = capacityPerArea * cellAreaSquareMeters,
                                };
                            }
                        }
                    }
                }
            }

            if (!parameters.enableLateralBankImbibition) {
                continue;
            }
            for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
                const StratifiedColumnSpan& span = volume.spans[spanIndex];
                const auto& existingRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
                if (!isSpanEffectivelyDry(span, existingRow) &&
                    span.carrierFluidPropertyRowIndex != flowFluidRowIndex) {
                    continue;
                }
                const double topAlreadyRequested = (topRequests[columnIndex].hasSurfaceFlowRequest &&
                                                    topRequests[columnIndex].targetSpanIndex == spanIndex)
                                                       ? topRequests[columnIndex].requestedFluidMassKilograms
                                                       : 0.0;
                const double spanAvailableRoomKilograms =
                    std::max(0.0, computeSpanRemainingPoreMassKilogramsPerSquareMeter(span, flowFluidRow) *
                                          cellAreaSquareMeters -
                                      topAlreadyRequested);
                if (!(spanAvailableRoomKilograms > 0.0)) {
                    continue;
                }
                const double spanHydraulicHead = 0.5 * (span.bottomElevationMeters + span.topElevationMeters) +
                                                 computeSpanCapillaryHeadMeters(span, catalog, flowFluidRow);
                const double conductivity =
                    computeSpanHydraulicConductivityMetersPerSecond(span, catalog, flowFluidRow, true);
                double rawBankRequestsSum = 0.0;
                std::array<BankImbibitionRequest, 4U> localBankRequests{};
                std::size_t localBankRequestCount = 0U;

                stratifiedContinuum::detail::forEachValidCardinalNeighborColumn(
                    columnIndex, volume,
                    [&](std::int64_t /*deltaEast*/, std::int64_t /*deltaNorth*/,
                        std::size_t neighborColumnIndex) noexcept {
                        const auto neighborEast =
                            static_cast<std::uint32_t>(neighborColumnIndex % volume.columnCountEast);
                        const auto neighborNorth =
                            static_cast<std::uint32_t>(neighborColumnIndex / volume.columnCountEast);
                        const auto neighborFlowCell = mapStratifiedColumnToSurfaceFlowCellIndex(
                            volume, neighborEast, neighborNorth, *surfaceFlowTarget);
                        if (!neighborFlowCell) {
                            return;
                        }
                        const auto& flowCell = surfaceFlowTarget->state->cells[*neighborFlowCell];
                        if (flowCell.mobileDepthMeters <= defaultBankImbibitionMinimumFlowDepthMeters) {
                            return;
                        }
                        const double fluidSurfaceElevationMeters =
                            flowCell.bedElevationMeters + flowCell.mobileDepthMeters;
                        const double wettedHeight = std::min(span.topElevationMeters, fluidSurfaceElevationMeters) -
                                                    std::max(span.bottomElevationMeters, flowCell.bedElevationMeters);
                        if (wettedHeight <= verticalContactToleranceMeters ||
                            fluidSurfaceElevationMeters <= spanHydraulicHead) {
                            return;
                        }
                        const double gradient =
                            (fluidSurfaceElevationMeters - spanHydraulicHead) /
                            std::max(0.5 * volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
                        const double rawMass = conductivity * gradient * stepDeltaSeconds * wettedHeight *
                                               volume.columnSpacingMeters * flowFluidDensity;
                        if (rawMass > 0.0 && localBankRequestCount < localBankRequests.size()) {
                            localBankRequests[localBankRequestCount++] = BankImbibitionRequest{
                                .sourceFlowCellIndex = *neighborFlowCell,
                                .targetSpanIndex = spanIndex,
                                .requestedFluidMassKilograms = rawMass,
                            };
                            rawBankRequestsSum += rawMass;
                        }
                    });

                const double spanCap = maximumPairwiseEquilibriumTransferFraction * spanAvailableRoomKilograms;
                const double spanRequestScale =
                    (rawBankRequestsSum > spanCap && rawBankRequestsSum > 0.0) ? (spanCap / rawBankRequestsSum) : 1.0;
                for (std::size_t localIndex = 0U; localIndex < localBankRequestCount; ++localIndex) {
                    BankImbibitionRequest request = localBankRequests[localIndex];
                    request.requestedFluidMassKilograms *= spanRequestScale;
                    chunkBankRequests.push_back(request);
                }
            }
        }
    });

    std::vector<world::CompensatedSum> totalRequestedByFlowCell(flowCellCount);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (topRequests[columnIndex].hasSurfaceFlowRequest) {
            world::accumulate(totalRequestedByFlowCell[topRequests[columnIndex].sourceFlowCellIndex],
                              topRequests[columnIndex].requestedFluidMassKilograms);
        }
    }
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        for (const auto& request : daytimeWorkspace.bankRequests.chunkEvents[chunkIndex]) {
            world::accumulate(totalRequestedByFlowCell[request.sourceFlowCellIndex],
                              request.requestedFluidMassKilograms);
        }
    }

    std::vector<double> flowCellDonorScale(flowCellCount, 1.0);
    for (std::size_t cellIndex = 0U; cellIndex < flowCellCount; ++cellIndex) {
        const double totalRequested = world::combined(totalRequestedByFlowCell[cellIndex]);
        if (totalRequested > 0.0) {
            const double availableMass = computeSurfaceFlowCellMobileFluidMassKilograms(*surfaceFlowTarget, cellIndex);
            flowCellDonorScale[cellIndex] = std::clamp(availableMass / totalRequested, 0.0, 1.0);
        }
    }

    world::CompensatedSum totalSurfaceInfiltrated{};
    world::CompensatedSum totalBankImbibed{};
    std::array<double, maximumCarrierFluidRows> drainedTraceFluidPerAreaByRow{};
    std::array<double, maximumReactiveSoluteSpeciesCount> drainedTraceSolutesPerArea{};
    auto applyFlowTransferToSpan = [&](std::size_t sourceFlowCellIndex, std::size_t targetSpanIndex,
                                       double rawRequestedMassKilograms, world::CompensatedSum& tallySum) {
        const double scaledMassKilograms = rawRequestedMassKilograms * flowCellDonorScale[sourceFlowCellIndex];
        if (!(scaledMassKilograms > 0.0)) {
            return;
        }
        double withdrawnFluidKilograms = 0.0;
        std::array<double, maximumReactiveSoluteSpeciesCount> withdrawnSolutesKilograms{};
        withdrawConservedFluidAndSolutesFromSurfaceFlowCell(*surfaceFlowTarget, sourceFlowCellIndex,
                                                            scaledMassKilograms, withdrawnFluidKilograms,
                                                            withdrawnSolutesKilograms);
        if (!(withdrawnFluidKilograms > 0.0)) {
            return;
        }
        StratifiedColumnSpan& span = volume.spans[targetSpanIndex];
        drainIncompatibleTraceFluidBeforeInfiltration(span, flowFluidRowIndex, catalog, drainedTraceFluidPerAreaByRow,
                                                      drainedTraceSolutesPerArea);
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter += withdrawnFluidKilograms / cellAreaSquareMeters;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
                withdrawnSolutesKilograms[speciesIndex] / cellAreaSquareMeters;
        }
        synchronizeSpanDerivedState(span, catalog);
        world::accumulate(tallySum, withdrawnFluidKilograms);
    };

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto& request = topRequests[columnIndex];
        if (request.hasSurfaceFlowRequest) {
            applyFlowTransferToSpan(request.sourceFlowCellIndex, request.targetSpanIndex,
                                    request.requestedFluidMassKilograms, totalSurfaceInfiltrated);
        }
    }
    for (const auto& chunkRequests : daytimeWorkspace.bankRequests.chunkEvents) {
        for (const auto& request : chunkRequests) {
            applyFlowTransferToSpan(request.sourceFlowCellIndex, request.targetSpanIndex,
                                    request.requestedFluidMassKilograms, totalBankImbibed);
        }
    }
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        const double drainedKilograms = drainedTraceFluidPerAreaByRow[rowIndex] * cellAreaSquareMeters;
        boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += drainedKilograms;
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] += drainedKilograms;
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            drainedTraceSolutesPerArea[speciesIndex] * cellAreaSquareMeters;
    }
    diagnosticsInOut.infiltratedSurfaceFlowFluidMassKilograms += world::combined(totalSurfaceInfiltrated);
    diagnosticsInOut.lateralBankImbibedFluidMassKilograms += world::combined(totalBankImbibed);
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
