#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalColumnDepositFinalizer.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityEvaluation.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityRoutingHelpers.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void applyPorePressureSlopeInstability(StratifiedMatterVolume& volume,
                                       const StratifiedContinuumMaterialCatalog& catalog,
                                       CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                       const SlopeInstabilityParameters& parameters,
                                       const CoseismicLoadingForcing* coseismicForcing, core::WorkQueue* workQueue,
                                       CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                       SlopeInstabilityDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (!parameters.enableSlopeInstability || columnCount == 0U || volume.spans.empty()) {
        return;
    }

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double gravity = catalog.surfaceGravityMetersPerSecondSquared;
    const double rawSeismicHorizontal =
        coseismicForcing != nullptr
            ? std::max(std::max(0.0, coseismicForcing->peakGroundAccelerationHorizontalMetersPerSecondSquared),
                       std::hypot(coseismicForcing->groundAccelerationEastMetersPerSecondSquared,
                                  coseismicForcing->groundAccelerationNorthMetersPerSecondSquared))
            : 0.0;
    const double rawSeismicVertical =
        coseismicForcing != nullptr
            ? std::max(std::max(0.0, coseismicForcing->peakGroundAccelerationVerticalMetersPerSecondSquared),
                       std::abs(coseismicForcing->groundAccelerationUpMetersPerSecondSquared))
            : 0.0;
    const bool hasSeismic = coseismicForcing != nullptr && coseismicForcing->enableCoseismicLoading &&
                            (rawSeismicHorizontal > 0.0 || rawSeismicVertical > 0.0);

    auto& continuumWorkspace = stratifiedContinuum::detail::acquireStratifiedContinuumStepWorkspace();
    auto& daytimeWorkspace = detail::acquireDaytimeCouplingWorkspace();

    struct SlopeInstabilityScratch {
        std::vector<detail::LandslideRoutedParcel> routedParcels{};
        std::vector<std::pair<std::uint32_t, std::uint32_t>> failingLocalRangeByColumn{};
        std::vector<double> minimumFactorByColumn{};
    };

    const auto acquireSlopeScratch = []() noexcept -> SlopeInstabilityScratch& {
        thread_local SlopeInstabilityScratch scratch{};
        return scratch;
    };
    SlopeInstabilityScratch& slopeScratch = acquireSlopeScratch();
    if (slopeScratch.routedParcels.size() < columnCount) {
        slopeScratch.routedParcels.resize(columnCount);
        slopeScratch.failingLocalRangeByColumn.resize(columnCount);
        slopeScratch.minimumFactorByColumn.resize(columnCount);
    }
    auto& routedParcels = slopeScratch.routedParcels;
    auto& failingLocalRangeByColumn = slopeScratch.failingLocalRangeByColumn;
    auto& minimumFactorByColumn = slopeScratch.minimumFactorByColumn;

    // Phase 1: Parallel Iverson (2000) factor-of-safety evaluation, detachment, and multi-span air-interval runout.
    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        routedParcels[columnIndex].active = false;
        const auto evaluated =
            detail::evaluateColumnSlopeInstability(columnIndex, volume, catalog, parameters, coseismicForcing,
                                                   hasSeismic, rawSeismicHorizontal, rawSeismicVertical, gravity);
        minimumFactorByColumn[columnIndex] = evaluated.minimumFactorOfSafety;
        if (evaluated.parcel.active) {
            failingLocalRangeByColumn[columnIndex] = evaluated.failingLocalRange;
            routedParcels[columnIndex] = evaluated.parcel;
        }
    });

    // Phase 2: Deterministic index-ordered gather of incoming deposits and floor-targeted debris deposition.
    daytimeWorkspace.incomingDeposits.resetForColumns(columnCount);
    daytimeWorkspace.columnTouched.assign(columnCount, 0U);
    auto& incomingByColumn = daytimeWorkspace.incomingDeposits;
    auto& columnTouched = daytimeWorkspace.columnTouched;
    world::CompensatedSum movedSolidSum{};
    world::CompensatedSum exportedSolidSum{};
    world::CompensatedSum exportedFluidSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> exportedFluidByRowSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> exportedSoluteSums{};
    std::uint64_t detachedColumns = 0U;
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        diagnosticsInOut.minimumFactorOfSafety =
            std::min(diagnosticsInOut.minimumFactorOfSafety, minimumFactorByColumn[columnIndex]);
        const auto& parcel = routedParcels[columnIndex];
        if (!parcel.active) {
            continue;
        }
        ++detachedColumns;
        columnTouched[columnIndex] = 1U;
        world::accumulate(movedSolidSum, parcel.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
        if (parcel.exportedOffTile) {
            world::accumulate(exportedSolidSum,
                              parcel.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
            for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
                const double fluidMass =
                    parcel.deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] * cellAreaSquareMeters;
                world::accumulate(exportedFluidByRowSums[rowIndex], fluidMass);
                world::accumulate(exportedFluidSum, fluidMass);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(
                        exportedSoluteSums[speciesIndex],
                        parcel.deposit.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] *
                            cellAreaSquareMeters);
                }
            }
            continue;
        }
        const auto deposit = parcel.hasSecondaryDestination
                                 ? detail::scaleMultiFluidDetachedDeposit(parcel.deposit, 0.5)
                                 : parcel.deposit;
        columnTouched[parcel.primaryDestinationColumnIndex] = 1U;
        incomingByColumn.append(parcel.primaryDestinationColumnIndex, parcel.primaryDestinationFloorElevationMeters,
                                deposit);
        if (parcel.hasSecondaryDestination) {
            columnTouched[parcel.secondaryDestinationColumnIndex] = 1U;
            incomingByColumn.append(parcel.secondaryDestinationColumnIndex,
                                    parcel.secondaryDestinationFloorElevationMeters, deposit);
        }
    }
    if (detachedColumns == 0U) {
        return;
    }

    continuumWorkspace.chunkedSpansArena.resetForColumns(columnCount);
    const std::size_t chunkCount = continuumWorkspace.chunkedSpansArena.activeChunkCount;
    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        StratifiedColumnSpanBucket surviving{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            if (!routedParcels[columnIndex].active) {
                continuumWorkspace.chunkedSpansArena.appendColumnElements(
                    chunkIndex, columnIndex,
                    std::span<const StratifiedColumnSpan>(volume.spans.data() + beginOffset, endOffset - beginOffset));
                continue;
            }
            const auto [failingStart, failingEnd] = failingLocalRangeByColumn[columnIndex];
            surviving.clear();
            surviving.appendRange(volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset),
                                  volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset + failingStart));
            surviving.appendRange(volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset + failingEnd),
                                  volume.spans.begin() + static_cast<std::ptrdiff_t>(endOffset));
            continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, surviving.asSpan());
        }
    });

    const auto finalized = detail::finalizeTouchedColumnDepositsAndPack(
        volume, catalog, continuumWorkspace.chunkedSpansArena, continuumWorkspace.secondaryChunkedSpansArena,
        &incomingByColumn, columnTouched, workQueue);
    boundaryFluxesInOut.landslideExportSolidMassKilograms +=
        world::combined(exportedSolidSum) + finalized.drainedSolidMassKilograms;
    boundaryFluxesInOut.landslideExportCarrierFluidMassKilograms += world::combined(exportedFluidSum);
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        boundaryFluxesInOut.landslideExportFluidMassByRowKilograms[rowIndex] +=
            world::combined(exportedFluidByRowSums[rowIndex]);
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.landslideExportSoluteMassKilograms[speciesIndex] +=
            world::combined(exportedSoluteSums[speciesIndex]);
    }
    detail::appendDrainedFluidAndSolutesToExternalSeepage(boundaryFluxesInOut, finalized);
    diagnosticsInOut.detachedColumnCount += detachedColumns;
    diagnosticsInOut.movedSolidMassKilograms += world::combined(movedSolidSum);

    if (parameters.synchronizeCoupledSurfaceFlowBeds) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
