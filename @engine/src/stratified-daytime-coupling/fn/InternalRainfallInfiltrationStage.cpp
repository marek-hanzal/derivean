#include "stratified-daytime-coupling/fn/InternalSurfaceInfiltrationStage.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalPorousSurfaceExchangeHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

void applyAtmosphericRainfallInfiltration(StratifiedMatterVolume& volume,
                                          const StratifiedContinuumMaterialCatalog& catalog,
                                          CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                          const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                          core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                          PorousSurfaceCouplingDiagnostics& diagnosticsInOut) {
    if (!parameters.enableRainfallInfiltration || !(parameters.precipitationFluxMetersPerSecond > 0.0) ||
        parameters.precipitationCarrierFluidRowIndex >= maximumCarrierFluidRows) {
        return;
    }
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();
    const std::uint32_t rainFluidRowIndex = parameters.precipitationCarrierFluidRowIndex;

    const auto& rainFluidRow = resolveCarrierFluidRow(catalog, rainFluidRowIndex);
    const double rainDensity = std::max(rainFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double rainVolumePerArea = parameters.precipitationFluxMetersPerSecond * stepDeltaSeconds;
    const double rainMassPerArea = rainVolumePerArea * rainDensity;
    std::array<double, maximumReactiveSoluteSpeciesCount> rainSolutePerArea{};
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        rainSolutePerArea[speciesIndex] =
            std::max(0.0, parameters.precipitationSoluteConcentrationsKilogramsPerCubicMeter[speciesIndex]) *
            rainVolumePerArea;
    }

    std::vector<double> infiltratedMassByColumn(columnCount, 0.0);
    std::vector<double> runoffFluidMassByColumn(columnCount, 0.0);
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> runoffSoluteMassByColumn(columnCount);
    std::vector<std::array<double, maximumCarrierFluidRows>> drainedTraceFluidByColumn(columnCount);
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> drainedTraceSolutesByColumn(columnCount);

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        double infiltratedPerArea = 0.0;
        if (beginOffset < endOffset) {
            StratifiedColumnSpan& topSpan = volume.spans[endOffset - 1U];
            const double capacityPerArea = computeTopInfiltrationCapacityMassPerAreaKilogramsPerSquareMeter(
                topSpan, 0.0, rainFluidRowIndex, stepDeltaSeconds, catalog);
            infiltratedPerArea = std::min(rainMassPerArea, capacityPerArea);
            if (infiltratedPerArea > 0.0) {
                drainIncompatibleTraceFluidBeforeInfiltration(topSpan, rainFluidRowIndex, catalog,
                                                              drainedTraceFluidByColumn[columnIndex],
                                                              drainedTraceSolutesByColumn[columnIndex]);
                const double infiltratedFraction = std::clamp(infiltratedPerArea / rainMassPerArea, 0.0, 1.0);
                topSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter += infiltratedPerArea;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    topSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
                        rainSolutePerArea[speciesIndex] * infiltratedFraction;
                }
                synchronizeSpanDerivedState(topSpan, catalog);
            }
        }
        infiltratedMassByColumn[columnIndex] = infiltratedPerArea * cellAreaSquareMeters;
        const double runoffPerArea = std::max(0.0, rainMassPerArea - infiltratedPerArea);
        const double runoffFraction =
            rainMassPerArea > 0.0 ? std::clamp(runoffPerArea / rainMassPerArea, 0.0, 1.0) : 0.0;
        runoffFluidMassByColumn[columnIndex] = runoffPerArea * cellAreaSquareMeters;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            runoffSoluteMassByColumn[columnIndex][speciesIndex] =
                rainSolutePerArea[speciesIndex] * runoffFraction * cellAreaSquareMeters;
        }
    });

    world::CompensatedSum totalRainInflow{};
    world::CompensatedSum totalInfiltrated{};
    world::CompensatedSum totalUncoupledRunoff{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> totalDrainedTraceFluidByRow{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> totalRainSoluteInflow{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> totalUncoupledRunoffSolute{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> totalDrainedTraceSolutes{};
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(totalRainInflow, rainMassPerArea * cellAreaSquareMeters);
        world::accumulate(totalInfiltrated, infiltratedMassByColumn[columnIndex]);
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            world::accumulate(totalDrainedTraceFluidByRow[rowIndex],
                              drainedTraceFluidByColumn[columnIndex][rowIndex] * cellAreaSquareMeters);
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(totalRainSoluteInflow[speciesIndex],
                              rainSolutePerArea[speciesIndex] * cellAreaSquareMeters);
            world::accumulate(totalDrainedTraceSolutes[speciesIndex],
                              drainedTraceSolutesByColumn[columnIndex][speciesIndex] * cellAreaSquareMeters);
        }
        if (!(runoffFluidMassByColumn[columnIndex] > 0.0)) {
            continue;
        }
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
        const auto mappedCell =
            hasValidFlow ? mapStratifiedColumnToSurfaceFlowCellIndex(volume, eastIndex, northIndex, *surfaceFlowTarget)
                         : std::nullopt;
        if (mappedCell && rainFluidRowIndex == surfaceFlowTarget->carrierFluidPropertyRowIndex) {
            depositConservedFluidAndSolutesIntoSurfaceFlowCell(
                *surfaceFlowTarget, *mappedCell, runoffFluidMassByColumn[columnIndex], rainDensity,
                parameters.precipitationTemperatureKelvin, runoffSoluteMassByColumn[columnIndex]);
            if (surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter == nullptr) {
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(totalUncoupledRunoffSolute[speciesIndex],
                                      runoffSoluteMassByColumn[columnIndex][speciesIndex]);
                }
            }
        } else {
            world::accumulate(totalUncoupledRunoff, runoffFluidMassByColumn[columnIndex]);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(totalUncoupledRunoffSolute[speciesIndex],
                                  runoffSoluteMassByColumn[columnIndex][speciesIndex]);
            }
        }
    }

    const double rainInflowKilograms = world::combined(totalRainInflow);
    const double uncoupledRunoffKilograms = world::combined(totalUncoupledRunoff);
    boundaryFluxesInOut.rainfallInflowCarrierFluidMassKilograms += rainInflowKilograms;
    boundaryFluxesInOut.rainfallInflowFluidMassByRowKilograms[rainFluidRowIndex] += rainInflowKilograms;
    boundaryFluxesInOut.uncoupledSurfaceRunoffFluidMassKilograms += uncoupledRunoffKilograms;
    boundaryFluxesInOut.uncoupledSurfaceRunoffFluidMassByRowKilograms[rainFluidRowIndex] += uncoupledRunoffKilograms;
    diagnosticsInOut.infiltratedRainfallFluidMassKilograms += world::combined(totalInfiltrated);
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        const double drainedRowKilograms = world::combined(totalDrainedTraceFluidByRow[rowIndex]);
        boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += drainedRowKilograms;
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] += drainedRowKilograms;
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.rainfallInflowSoluteMassKilograms[speciesIndex] +=
            world::combined(totalRainSoluteInflow[speciesIndex]);
        boundaryFluxesInOut.uncoupledSurfaceRunoffSoluteMassKilograms[speciesIndex] +=
            world::combined(totalUncoupledRunoffSolute[speciesIndex]);
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(totalDrainedTraceSolutes[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
