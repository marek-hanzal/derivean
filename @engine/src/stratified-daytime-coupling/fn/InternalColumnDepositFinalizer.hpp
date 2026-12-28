#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiSpanAirIntervalHelpers.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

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
    std::vector<std::vector<stratifiedContinuum::StratifiedColumnSpan>>& updatedColumns,
    std::vector<std::vector<TargetedColumnDeposit>>* incomingDepositsByColumn,
    const std::vector<std::uint8_t>& columnTouched, core::WorkQueue* workQueue) {
    const std::size_t columnCount = updatedColumns.size();
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;

    std::vector<double> drainedSolidByColumn(columnCount, 0.0);
    std::vector<std::array<double, stratifiedContinuum::maximumCarrierFluidRows>> drainedFluidByRowByColumn(
        columnCount);
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>> drainedSolutesByColumn(
        columnCount);

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        if (columnTouched[columnIndex] == 0U) {
            return;
        }
        if (incomingDepositsByColumn != nullptr) {
            for (TargetedColumnDeposit& targeted : (*incomingDepositsByColumn)[columnIndex]) {
                if (!targeted.deposit.hasAnyMass()) {
                    continue;
                }
                std::size_t insertionIndex = updatedColumns[columnIndex].size();
                double ceilingCapElevationMeters = std::numeric_limits<double>::infinity();
                if (std::isfinite(targeted.targetFloorElevationMeters)) {
                    const ResolvedAirInterval resolved = resolveColumnClosestAirInterval(
                        updatedColumns[columnIndex], volume.basalElevationMeters, targeted.targetFloorElevationMeters);
                    insertionIndex = resolved.insertionIndex;
                    ceilingCapElevationMeters = resolved.ceilingElevationMeters;
                }
                depositMultiFluidTalusAtInsertionIndex(
                    targeted.deposit, updatedColumns[columnIndex], insertionIndex, volume.basalElevationMeters,
                    ceilingCapElevationMeters, catalog, drainedSolidByColumn[columnIndex],
                    drainedFluidByRowByColumn[columnIndex], drainedSolutesByColumn[columnIndex]);
            }
        }
        canonicalizeColumnSpansWithPerRowDrain(updatedColumns[columnIndex], catalog, drainedSolidByColumn[columnIndex],
                                               drainedFluidByRowByColumn[columnIndex],
                                               drainedSolutesByColumn[columnIndex]);
    });

    stratifiedContinuum::detail::packCanonicalColumnSpansIntoVolume(updatedColumns, volume);

    world::CompensatedSum solidSum{};
    world::CompensatedSum totalFluidSum{};
    std::array<world::CompensatedSum, stratifiedContinuum::maximumCarrierFluidRows> fluidRowSums{};
    std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> soluteSums{};
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(solidSum, drainedSolidByColumn[columnIndex] * cellAreaSquareMeters);
        for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
            const double fluidKilograms = drainedFluidByRowByColumn[columnIndex][rowIndex] * cellAreaSquareMeters;
            world::accumulate(fluidRowSums[rowIndex], fluidKilograms);
            world::accumulate(totalFluidSum, fluidKilograms);
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            world::accumulate(soluteSums[speciesIndex],
                              drainedSolutesByColumn[columnIndex][speciesIndex] * cellAreaSquareMeters);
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
