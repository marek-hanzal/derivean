#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct ColumnDepositFinalizationOutputs {
    double drainedSolidMassKilograms = 0.0;
    double drainedFluidMassKilograms = 0.0;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> drainedSoluteMassKilograms{};
};

// Deposits incoming fragmented matter on top of touched columns, canonicalizes touched columns in
// parallel (1T == NT deterministic), repacks the volume CSR arrays, and returns exact Neumaier-summed
// drained solid/fluid/solute totals for boundary flux accounting.
inline ColumnDepositFinalizationOutputs finalizeTouchedColumnDepositsAndPack(
    stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    std::vector<std::vector<stratifiedContinuum::StratifiedColumnSpan>>& updatedColumns,
    std::vector<stratifiedContinuum::detail::DetachedTalusDeposit>* incomingTopDepositsByColumn,
    const std::vector<std::uint8_t>& columnTouched, core::WorkQueue* workQueue) {
    const std::size_t columnCount = updatedColumns.size();
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;

    std::vector<double> drainedSolidByColumn(columnCount, 0.0);
    std::vector<double> drainedFluidByColumn(columnCount, 0.0);
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>> drainedSolutesByColumn(
        columnCount);

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        if (columnTouched[columnIndex] == 0U) {
            return;
        }
        if (incomingTopDepositsByColumn != nullptr && (*incomingTopDepositsByColumn)[columnIndex].hasAnyMass()) {
            stratifiedContinuum::detail::depositTalusAtInsertionIndex(
                (*incomingTopDepositsByColumn)[columnIndex], updatedColumns[columnIndex],
                updatedColumns[columnIndex].size(), volume.basalElevationMeters,
                std::numeric_limits<double>::infinity(), catalog, drainedSolidByColumn[columnIndex],
                drainedFluidByColumn[columnIndex], drainedSolutesByColumn[columnIndex]);
        }
        stratifiedContinuum::canonicalizeColumnSpans(
            updatedColumns[columnIndex], catalog, drainedSolidByColumn[columnIndex], drainedFluidByColumn[columnIndex],
            drainedSolutesByColumn[columnIndex]);
    });

    stratifiedContinuum::detail::packCanonicalColumnSpansIntoVolume(updatedColumns, volume);

    world::CompensatedSum solidSum{};
    world::CompensatedSum fluidSum{};
    std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> soluteSums{};
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(solidSum, drainedSolidByColumn[columnIndex] * cellAreaSquareMeters);
        world::accumulate(fluidSum, drainedFluidByColumn[columnIndex] * cellAreaSquareMeters);
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            world::accumulate(soluteSums[speciesIndex],
                              drainedSolutesByColumn[columnIndex][speciesIndex] * cellAreaSquareMeters);
        }
    }

    ColumnDepositFinalizationOutputs outputs{};
    outputs.drainedSolidMassKilograms = world::combined(solidSum);
    outputs.drainedFluidMassKilograms = world::combined(fluidSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        outputs.drainedSoluteMassKilograms[speciesIndex] = world::combined(soluteSums[speciesIndex]);
    }
    return outputs;
}

inline void appendDrainedFluidAndSolutesToExternalSeepage(CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                                          const ColumnDepositFinalizationOutputs& finalized) noexcept {
    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += finalized.drainedFluidMassKilograms;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            finalized.drainedSoluteMassKilograms[speciesIndex];
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
