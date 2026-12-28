#include "stratified-daytime-coupling/fn/AerodynamicSpanDeflation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalAerodynamicDeflationHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalColumnDepositFinalizer.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void applyAerodynamicSpanDeflation(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                   CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                   const AerodynamicDeflationForcing& forcing, double stepDeltaSeconds,
                                   core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                   AerodynamicDeflationDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (!forcing.enableAerodynamicDeflation || columnCount == 0U || volume.spans.empty() || !(stepDeltaSeconds > 0.0) ||
        !(forcing.airDensityKilogramsPerCubicMeter > 0.0) || !(forcing.surfaceDragCoefficient > 0.0)) {
        return;
    }

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double spacingMeters = std::max(volume.columnSpacingMeters, minimumCoupledCellSpacingMeters);
    const double gravity = std::max(catalog.surfaceGravityMetersPerSecondSquared, 0.05);
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();

    auto& continuumWorkspace = stratifiedContinuum::detail::acquireStratifiedContinuumStepWorkspace();
    auto& daytimeWorkspace = detail::acquireDaytimeCouplingWorkspace();
    continuumWorkspace.chunkedSpansArena.resetForColumns(columnCount);
    const std::size_t chunkCount = continuumWorkspace.chunkedSpansArena.activeChunkCount;
    std::vector<std::array<detail::DeflationSplitFlux, 2U>> emittedTransfers(columnCount);
    std::vector<double> deflatedSolidMassByColumn(columnCount, 0.0);

    // Phase 1: Parallel top-span shear-threshold evaluation and upwind-split detachment.
    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        StratifiedColumnSpanBucket columnSpans{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            columnSpans.assignRange(volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset),
                                    volume.spans.begin() + static_cast<std::ptrdiff_t>(endOffset));
            if (columnSpans.empty()) {
                continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                          columnSpans.asSpan());
                continue;
            }
            const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
            const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
            if (hasValidFlow) {
                if (const auto flowCell =
                        mapStratifiedColumnToSurfaceFlowCellIndex(volume, eastIndex, northIndex, *surfaceFlowTarget)) {
                    if (surfaceFlowTarget->state->cells[*flowCell].mobileDepthMeters >
                        defaultAerodynamicSubmergedDepthCutoffMeters) {
                        continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                                  columnSpans.asSpan());
                        continue;
                    }
                }
            }

            const auto [windEast, windNorth] =
                detail::evaluateLocalWindVelocityMetersPerSecond(volume, eastIndex, northIndex, forcing);
            const double windSpeedSquared = windEast * windEast + windNorth * windNorth;
            if (!(windSpeedSquared > 0.0)) {
                continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                          columnSpans.asSpan());
                continue;
            }
            const double windShearStressPascals =
                forcing.airDensityKilogramsPerCubicMeter * forcing.surfaceDragCoefficient * windSpeedSquared;
            StratifiedColumnSpan& topSpan = columnSpans.back();
            const double criticalShearStressPascals = computeAerodynamicCriticalShearStressPascals(
                topSpan, catalog, forcing.airDensityKilogramsPerCubicMeter, forcing.clayMassFractionPercent,
                forcing.cementationShearCouplingFactor);
            if (!(windShearStressPascals > criticalShearStressPascals)) {
                continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                          columnSpans.asSpan());
                continue;
            }

            const double excessSpeedSquared =
                (windShearStressPascals - criticalShearStressPascals) / forcing.airDensityKilogramsPerCubicMeter;
            const double criticalFrictionVelocity =
                std::sqrt(criticalShearStressPascals / forcing.airDensityKilogramsPerCubicMeter);
            const double saltationFlux =
                std::max(0.0, forcing.saltationTransportEfficiency) * aerodynamicExcessStressFluxCoefficient *
                (forcing.airDensityKilogramsPerCubicMeter / gravity) * criticalFrictionVelocity * excessSpeedSquared;
            const double deflatedSolidPerArea =
                std::min((saltationFlux * stepDeltaSeconds) / spacingMeters, topSpan.solidMassKilogramsPerSquareMeter);
            if (!(deflatedSolidPerArea > 0.0)) {
                continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                          columnSpans.asSpan());
                continue;
            }

            const double removedFraction = std::clamp(
                deflatedSolidPerArea / std::max(topSpan.solidMassKilogramsPerSquareMeter, 1.0e-18), 0.0, 1.0);
            const double removedFluidPerArea =
                topSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter * removedFraction;
            std::array<double, maximumReactiveSoluteSpeciesCount> removedSolutesPerArea{};
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                removedSolutesPerArea[speciesIndex] =
                    topSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * removedFraction;
            }

            detail::MultiFluidDetachedDeposit detached{};
            detail::accumulateMultiFluidDetachedMatter(detached, topSpan, deflatedSolidPerArea, removedFluidPerArea,
                                                       removedSolutesPerArea);
            deflatedSolidMassByColumn[columnIndex] = deflatedSolidPerArea * cellAreaSquareMeters;

            if (removedFraction >= 1.0 - 1.0e-12) {
                columnSpans.pop_back();
            } else {
                const double thickness = topSpan.topElevationMeters - topSpan.bottomElevationMeters;
                topSpan.topElevationMeters = topSpan.bottomElevationMeters + thickness * (1.0 - removedFraction);
                topSpan.solidMassKilogramsPerSquareMeter -= deflatedSolidPerArea;
                topSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= removedFluidPerArea;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    topSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -=
                        removedSolutesPerArea[speciesIndex];
                }
                synchronizeSpanDerivedState(topSpan, catalog);
            }
            continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, columnSpans.asSpan());
            detail::populateUpwindDeflationSplitTransfers(volume, eastIndex, northIndex, windEast, windNorth, detached,
                                                          emittedTransfers[columnIndex]);
        }
    });

    // Phase 2: Deterministic index-ordered gather into downwind columns and per-row export ledger.
    daytimeWorkspace.incomingDeposits.resetForColumns(columnCount);
    daytimeWorkspace.columnTouched.assign(columnCount, 0U);
    auto& incomingByColumn = daytimeWorkspace.incomingDeposits;
    auto& columnTouched = daytimeWorkspace.columnTouched;
    world::CompensatedSum deflatedSum{};
    world::CompensatedSum inTileSum{};
    world::CompensatedSum exportedSolidSum{};
    world::CompensatedSum exportedFluidSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> exportedFluidByRowSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> exportedSoluteSums{};

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (deflatedSolidMassByColumn[columnIndex] > 0.0) {
            columnTouched[columnIndex] = 1U;
            world::accumulate(deflatedSum, deflatedSolidMassByColumn[columnIndex]);
        }
        for (const auto& splitFlux : emittedTransfers[columnIndex]) {
            if (!splitFlux.deposit.hasAnyMass()) {
                continue;
            }
            if (splitFlux.hasDestination) {
                columnTouched[splitFlux.destinationColumnIndex] = 1U;
                incomingByColumn.append(splitFlux.destinationColumnIndex, std::numeric_limits<double>::infinity(),
                                        splitFlux.deposit);
                world::accumulate(inTileSum,
                                  splitFlux.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
            } else {
                world::accumulate(exportedSolidSum,
                                  splitFlux.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
                for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
                    const double fluidMass =
                        splitFlux.deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] * cellAreaSquareMeters;
                    world::accumulate(exportedFluidByRowSums[rowIndex], fluidMass);
                    world::accumulate(exportedFluidSum, fluidMass);
                    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount;
                         ++speciesIndex) {
                        world::accumulate(
                            exportedSoluteSums[speciesIndex],
                            splitFlux.deposit
                                    .soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] *
                                cellAreaSquareMeters);
                    }
                }
            }
        }
    }
    if (world::combined(deflatedSum) <= 0.0) {
        return;
    }

    const auto finalized = detail::finalizeTouchedColumnDepositsAndPack(
        volume, catalog, continuumWorkspace.chunkedSpansArena, continuumWorkspace.secondaryChunkedSpansArena,
        &incomingByColumn, columnTouched, workQueue);
    const double totalExportedSolid = world::combined(exportedSolidSum) + finalized.drainedSolidMassKilograms;
    boundaryFluxesInOut.aeolianExportSolidMassKilograms += totalExportedSolid;
    boundaryFluxesInOut.aeolianExportCarrierFluidMassKilograms += world::combined(exportedFluidSum);
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        boundaryFluxesInOut.aeolianExportFluidMassByRowKilograms[rowIndex] +=
            world::combined(exportedFluidByRowSums[rowIndex]);
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.aeolianExportSoluteMassKilograms[speciesIndex] +=
            world::combined(exportedSoluteSums[speciesIndex]);
    }
    detail::appendDrainedFluidAndSolutesToExternalSeepage(boundaryFluxesInOut, finalized);
    diagnosticsInOut.deflatedSolidMassKilograms += world::combined(deflatedSum);
    diagnosticsInOut.transportedInTileSolidMassKilograms += world::combined(inTileSum);
    diagnosticsInOut.exportedBoundarySolidMassKilograms += totalExportedSolid;

    if (forcing.synchronizeCoupledSurfaceFlowBeds) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
