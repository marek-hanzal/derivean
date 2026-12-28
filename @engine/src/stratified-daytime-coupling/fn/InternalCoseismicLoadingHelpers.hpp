#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/schema/CollapsedDebrisRecord.hpp"
#include "stratified-daytime-coupling/schema/CoseismicSpanLoadingDiagnostics.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

inline void resetAirGapCollapseStateAndFlushTalus(
    MultiFluidDetachedDeposit& pendingFloorTalus,
    std::vector<stratifiedContinuum::StratifiedColumnSpan>& updatedColumnSpans, double basalElevationMeters,
    double ceilingElevationMeters, const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut,
    bool& cascadeCollapseActiveOut, std::size_t& activeAirGapInsertionIndexOut) {
    cascadeCollapseActiveOut = false;
    if (pendingFloorTalus.hasAnyMass()) {
        depositMultiFluidTalusAtInsertionIndex(pendingFloorTalus, updatedColumnSpans, updatedColumnSpans.size(),
                                               basalElevationMeters, ceilingElevationMeters, catalog,
                                               drainedSolidPerAreaInOut, drainedFluidByRowPerAreaInOut,
                                               drainedSolutesPerAreaInOut);
    }
    activeAirGapInsertionIndexOut = updatedColumnSpans.size();
}

[[nodiscard]] inline CollapsedDebrisRecord buildCollapsedDebrisRecord(
    std::uint32_t eastIndex, std::uint32_t northIndex, const stratifiedContinuum::StratifiedColumnSpan& span,
    double cellAreaSquareMeters, double launchEastAcceleration, double launchNorthAcceleration,
    double launchUpAcceleration, bool exported) noexcept {
    CollapsedDebrisRecord record{};
    record.sourceColumnEastIndex = eastIndex;
    record.sourceColumnNorthIndex = northIndex;
    record.sourceBottomElevationMeters = span.bottomElevationMeters;
    record.sourceTopElevationMeters = span.topElevationMeters;
    record.materialPropertyRowIndex = span.materialPropertyRowIndex;
    record.carrierFluidPropertyRowIndex = span.poreFluid.carrierFluidPropertyRowIndex;
    record.effectiveSolidGrainDensityKilogramsPerCubicMeter = span.effectiveSolidGrainDensityKilogramsPerCubicMeter;
    record.temperatureKelvin = span.temperatureKelvin;
    record.solidMassKilograms = span.solidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
    record.carrierFluidMassKilograms = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        record.dissolvedSoluteMassKilograms[speciesIndex] =
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * cellAreaSquareMeters;
    }
    record.launchVelocityEastMetersPerSecond = launchEastAcceleration * coseismicBallisticImpulseDurationSeconds;
    record.launchVelocityNorthMetersPerSecond = launchNorthAcceleration * coseismicBallisticImpulseDurationSeconds;
    record.launchVelocityUpMetersPerSecond = launchUpAcceleration * coseismicBallisticImpulseDurationSeconds;
    record.exportedFromStratifiedVolume = exported;
    return record;
}

inline void reduceCoseismicColumnOutputs(
    double cellAreaSquareMeters, const std::vector<std::uint64_t>& collapsedByColumn,
    const std::vector<std::uint64_t>& fracturedByColumn,
    const std::vector<std::vector<CollapsedDebrisRecord>>& columnDebrisRecords,
    const std::vector<double>& ballisticSolidByColumn,
    const std::vector<std::array<double, stratifiedContinuum::maximumCarrierFluidRows>>& ballisticFluidByRowByColumn,
    const std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>&
        ballisticSolutesByColumn,
    const std::vector<double>& drainedSolidByColumn,
    const std::vector<std::array<double, stratifiedContinuum::maximumCarrierFluidRows>>& drainedFluidByRowByColumn,
    const std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>&
        drainedSolutesByColumn,
    CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut, CoseismicSpanLoadingDiagnostics& diagnosticsInOut) {
    using namespace stratifiedContinuum;
    world::CompensatedSum ballisticSolidSum{};
    world::CompensatedSum ballisticFluidSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> ballisticFluidByRowSums{};
    world::CompensatedSum drainedSolidSum{};
    world::CompensatedSum drainedFluidSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> drainedFluidByRowSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> ballisticSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> drainedSoluteSums{};

    for (std::size_t columnIndex = 0U; columnIndex < collapsedByColumn.size(); ++columnIndex) {
        diagnosticsInOut.collapsedSpanCount += collapsedByColumn[columnIndex];
        diagnosticsInOut.fracturedSpanCount += fracturedByColumn[columnIndex];
        for (const auto& record : columnDebrisRecords[columnIndex]) {
            diagnosticsInOut.collapsedDebrisRecords.push_back(record);
        }
        world::accumulate(ballisticSolidSum, ballisticSolidByColumn[columnIndex]);
        world::accumulate(drainedSolidSum, drainedSolidByColumn[columnIndex] * cellAreaSquareMeters);
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            const double ballisticFluid = ballisticFluidByRowByColumn[columnIndex][rowIndex];
            const double drainedFluid = drainedFluidByRowByColumn[columnIndex][rowIndex] * cellAreaSquareMeters;
            world::accumulate(ballisticFluidByRowSums[rowIndex], ballisticFluid);
            world::accumulate(ballisticFluidSum, ballisticFluid);
            world::accumulate(drainedFluidByRowSums[rowIndex], drainedFluid);
            world::accumulate(drainedFluidSum, drainedFluid);
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(ballisticSoluteSums[speciesIndex], ballisticSolutesByColumn[columnIndex][speciesIndex]);
            world::accumulate(drainedSoluteSums[speciesIndex],
                              drainedSolutesByColumn[columnIndex][speciesIndex] * cellAreaSquareMeters);
        }
    }

    boundaryFluxesInOut.ballisticExportSolidMassKilograms += world::combined(ballisticSolidSum);
    boundaryFluxesInOut.ballisticExportCarrierFluidMassKilograms += world::combined(ballisticFluidSum);
    boundaryFluxesInOut.weatheredExportSolidMassKilograms += world::combined(drainedSolidSum);
    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += world::combined(drainedFluidSum);
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        boundaryFluxesInOut.ballisticExportFluidMassByRowKilograms[rowIndex] +=
            world::combined(ballisticFluidByRowSums[rowIndex]);
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] +=
            world::combined(drainedFluidByRowSums[rowIndex]);
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.ballisticExportSoluteMassKilograms[speciesIndex] +=
            world::combined(ballisticSoluteSums[speciesIndex]);
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(drainedSoluteSums[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
