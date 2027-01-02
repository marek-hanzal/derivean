#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiSpanAirIntervalHelpers.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct ColumnDepositFinalizationOutputs {
    double drainedSolidMassKilograms = 0.0;
    double drainedFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> drainedFluidMassByRowKilograms{};
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> drainedSoluteMassKilograms{};
};

// Deposits targeted multi-fluid fragmented matter onto each touched column's resolved air-interval floor
// (or open-sky top when targetFloorElevationMeters is non-finite) without carrier-fluid transmutation,
// canonicalizes touched columns in parallel (1T == NT deterministic), repacks volume CSR arrays,
// and returns exact Neumaier-summed drained solid, per-row fluid, and solute totals.
inline ColumnDepositFinalizationOutputs finalizeTouchedColumnDepositsAndPack(
    stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    const stratifiedContinuum::StratifiedColumnSpanArena& inputChunkedColumns,
    stratifiedContinuum::StratifiedColumnSpanArena& outputChunkedColumns,
    FlatColumnTargetedDepositTable* incomingDepositsByColumn, const std::vector<std::uint8_t>& columnTouched,
    core::WorkQueue* workQueue) {
    const std::size_t columnCount = inputChunkedColumns.activeColumnCount;
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    auto& workspace = acquireDaytimeCouplingWorkspace();

    outputChunkedColumns.resetForColumns(columnCount);
    const std::size_t chunkCount = outputChunkedColumns.activeChunkCount;
    workspace.chunkDrainedSolid.assign(chunkCount, 0.0);
    workspace.chunkDrainedFluidByRow.assign(chunkCount, {});
    workspace.chunkDrainedSolutes.assign(chunkCount, {});

    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * stratifiedContinuum::deterministicChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + stratifiedContinuum::deterministicChunkColumns);
        const auto& inputChunk = inputChunkedColumns.chunkElements[chunkIndex];
        std::size_t readCursor = 0U;
        stratifiedContinuum::StratifiedColumnSpanBucket columnSpans{};
        double drainedSolid = 0.0;
        std::array<double, stratifiedContinuum::maximumCarrierFluidRows> drainedFluidByRow{};
        std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> drainedSolutes{};

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t inputCount = inputChunkedColumns.columnElementCounts[columnIndex];
            const auto sliceBegin = inputChunk.begin() + static_cast<std::ptrdiff_t>(readCursor);
            const auto sliceEnd = sliceBegin + static_cast<std::ptrdiff_t>(inputCount);
            readCursor += inputCount;
            if (columnTouched[columnIndex] == 0U) {
                outputChunkedColumns.appendColumnElements(chunkIndex, columnIndex,
                                                          std::span<const stratifiedContinuum::StratifiedColumnSpan>(
                                                              inputChunk.data() + readCursor - inputCount, inputCount));
                continue;
            }
            columnSpans.assignRange(sliceBegin, sliceEnd);
            if (incomingDepositsByColumn != nullptr) {
                std::uint32_t nodeCursor = incomingDepositsByColumn->headNodeIndices[columnIndex];
                while (nodeCursor != invalidTargetedDepositNodeIndex) {
                    TargetedColumnDeposit& targeted = incomingDepositsByColumn->nodes[nodeCursor].entry;
                    nodeCursor = incomingDepositsByColumn->nodes[nodeCursor].nextNodeIndex;
                    if (!targeted.deposit.hasAnyMass()) {
                        continue;
                    }
                    std::size_t insertionIndex = columnSpans.size();
                    double ceilingCapElevationMeters = std::numeric_limits<double>::infinity();
                    if (std::isfinite(targeted.targetFloorElevationMeters)) {
                        const ResolvedAirInterval resolved = resolveColumnClosestAirInterval(
                            columnSpans.asSpan(), volume.basalElevationMeters, targeted.targetFloorElevationMeters);
                        insertionIndex = resolved.insertionIndex;
                        ceilingCapElevationMeters = resolved.ceilingElevationMeters;
                    }
                    depositMultiFluidTalusAtInsertionIndex(targeted.deposit, columnSpans, insertionIndex,
                                                           volume.basalElevationMeters, ceilingCapElevationMeters,
                                                           catalog, drainedSolid, drainedFluidByRow, drainedSolutes);
                }
            }
            canonicalizeColumnSpansWithPerRowDrain(columnSpans, catalog, drainedSolid, drainedFluidByRow,
                                                   drainedSolutes);
            outputChunkedColumns.appendColumnElements(chunkIndex, columnIndex, columnSpans.asSpan());
        }
        workspace.chunkDrainedSolid[chunkIndex] = drainedSolid;
        workspace.chunkDrainedFluidByRow[chunkIndex] = drainedFluidByRow;
        workspace.chunkDrainedSolutes[chunkIndex] = drainedSolutes;
    });

    stratifiedContinuum::detail::packChunkedColumnSpansIntoVolume(outputChunkedColumns, volume);

    world::CompensatedSum solidSum{};
    world::CompensatedSum totalFluidSum{};
    std::array<world::CompensatedSum, stratifiedContinuum::maximumCarrierFluidRows> fluidRowSums{};
    std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> soluteSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(solidSum, workspace.chunkDrainedSolid[chunkIndex] * cellAreaSquareMeters);
        for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
            const double fluidKilograms = workspace.chunkDrainedFluidByRow[chunkIndex][rowIndex] * cellAreaSquareMeters;
            world::accumulate(fluidRowSums[rowIndex], fluidKilograms);
            world::accumulate(totalFluidSum, fluidKilograms);
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            world::accumulate(soluteSums[speciesIndex],
                              workspace.chunkDrainedSolutes[chunkIndex][speciesIndex] * cellAreaSquareMeters);
        }
    }

    ColumnDepositFinalizationOutputs outputs{};
    outputs.drainedSolidMassKilograms = world::combined(solidSum);
    outputs.drainedFluidMassKilograms = world::combined(totalFluidSum);
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        outputs.drainedFluidMassByRowKilograms[rowIndex] = world::combined(fluidRowSums[rowIndex]);
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        outputs.drainedSoluteMassKilograms[speciesIndex] = world::combined(soluteSums[speciesIndex]);
    }
    return outputs;
}

inline void appendDrainedFluidAndSolutesToExternalSeepage(CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                                          const ColumnDepositFinalizationOutputs& finalized) noexcept {
    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += finalized.drainedFluidMassKilograms;
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] +=
            finalized.drainedFluidMassByRowKilograms[rowIndex];
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            finalized.drainedSoluteMassKilograms[speciesIndex];
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
