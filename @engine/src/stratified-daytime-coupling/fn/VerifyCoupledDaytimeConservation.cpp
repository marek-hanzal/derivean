#include "stratified-daytime-coupling/fn/VerifyCoupledDaytimeConservation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedDaytimeCoupling {

namespace {

struct PoolConservationAccumulator {
    double relativeTolerance = 0.0;
    double maximumRelativeError = 0.0;
    bool allPoolsConserved = true;

    double evaluate(double initialMassKilograms, double finalMassKilograms,
                    double expectedMassDeltaKilograms) noexcept {
        const double balanceResidualKilograms =
            (finalMassKilograms - initialMassKilograms) - expectedMassDeltaKilograms;
        const double denominatorScaleKilograms =
            std::max({std::abs(initialMassKilograms), std::abs(finalMassKilograms),
                      std::abs(expectedMassDeltaKilograms), defaultCoupledConservationAbsoluteFloorKilograms});
        const double relativeDiscrepancy = std::abs(balanceResidualKilograms) / denominatorScaleKilograms;
        const bool withinBounds = std::isfinite(initialMassKilograms) && std::isfinite(finalMassKilograms) &&
                                  std::isfinite(expectedMassDeltaKilograms) && std::isfinite(relativeDiscrepancy) &&
                                  finalMassKilograms >= -defaultCoupledConservationAbsoluteFloorKilograms &&
                                  relativeDiscrepancy <= relativeTolerance;
        maximumRelativeError =
            std::max(maximumRelativeError, std::isfinite(relativeDiscrepancy) ? relativeDiscrepancy : 1.0);
        allPoolsConserved = allPoolsConserved && withinBounds;
        return balanceResidualKilograms;
    }
};

} // namespace

CoupledDaytimeMassInventory computeCoupledDaytimeMassInventory(
    const stratifiedContinuum::StratifiedMatterVolume& volume,
    const CoupledSurfaceFlowTarget* surfaceFlowTarget) noexcept {
    CoupledDaytimeMassInventory inventory{};
    inventory.stratifiedInventory = stratifiedContinuum::computeStratifiedVolumeMassInventory(volume);

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    std::array<world::CompensatedSum, stratifiedContinuum::maximumCarrierFluidRows> stratifiedFluidRowSums{};
    for (const auto& span : volume.spans) {
        const std::uint32_t fluidRowIndex = span.poreFluid.carrierFluidPropertyRowIndex;
        if (fluidRowIndex >= stratifiedContinuum::maximumCarrierFluidRows) {
            inventory.hasInvalidCarrierFluidRowIndex = true;
            continue;
        }
        world::accumulate(stratifiedFluidRowSums[fluidRowIndex],
                          span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters);
    }
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        inventory.stratifiedCarrierFluidMassByRowKilograms[rowIndex] =
            world::combined(stratifiedFluidRowSums[rowIndex]);
    }

    if (surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid()) {
        world::CompensatedSum mobileFluidSum{};
        world::CompensatedSum accretedSolidSum{};
        std::array<world::CompensatedSum, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> surfaceSoluteSums{};
        const std::size_t cellCount = surfaceFlowTarget->state->cells.size();
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cell = surfaceFlowTarget->state->cells[cellIndex];
            const double cellArea = std::max(surfaceFlowTarget->graph->cellAreasSquareMeters[cellIndex], 0.0);
            const double density = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
            world::accumulate(mobileFluidSum, std::max(cell.mobileDepthMeters, 0.0) * cellArea * density);
            world::accumulate(accretedSolidSum, std::max(cell.accretedBedThicknessMeters, 0.0) * cellArea * density);
            if (surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr) {
                const auto& cellSolutes =
                    (*surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter)[cellIndex];
                for (std::size_t speciesIndex = 0U;
                     speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(surfaceSoluteSums[speciesIndex],
                                      std::max(0.0, cellSolutes[speciesIndex]) * cellArea);
                }
            }
        }
        inventory.surfaceFlowMobileFluidMassKilograms = world::combined(mobileFluidSum);
        inventory.surfaceFlowAccretedSolidMassKilograms = world::combined(accretedSolidSum);
        if (surfaceFlowTarget->carrierFluidPropertyRowIndex < stratifiedContinuum::maximumCarrierFluidRows) {
            inventory.surfaceFlowMobileFluidMassByRowKilograms[surfaceFlowTarget->carrierFluidPropertyRowIndex] =
                inventory.surfaceFlowMobileFluidMassKilograms;
        } else {
            inventory.hasInvalidCarrierFluidRowIndex = true;
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            inventory.surfaceFlowSoluteMassKilograms[speciesIndex] = world::combined(surfaceSoluteSums[speciesIndex]);
        }
    }

    inventory.totalCoupledSolidMassKilograms =
        inventory.stratifiedInventory.totalSolidMassKilograms + inventory.surfaceFlowAccretedSolidMassKilograms;
    inventory.totalCoupledFluidMassKilograms =
        inventory.stratifiedInventory.totalCarrierFluidMassKilograms + inventory.surfaceFlowMobileFluidMassKilograms;
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        inventory.totalCoupledFluidMassByRowKilograms[rowIndex] =
            inventory.stratifiedCarrierFluidMassByRowKilograms[rowIndex] +
            inventory.surfaceFlowMobileFluidMassByRowKilograms[rowIndex];
    }

    world::CompensatedSum totalSystemSum{};
    world::accumulate(totalSystemSum, inventory.totalCoupledSolidMassKilograms);
    world::accumulate(totalSystemSum, inventory.totalCoupledFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        inventory.totalCoupledSoluteMassKilograms[speciesIndex] =
            inventory.stratifiedInventory.totalDissolvedSoluteMassKilograms[speciesIndex] +
            inventory.surfaceFlowSoluteMassKilograms[speciesIndex];
        world::accumulate(totalSystemSum, inventory.totalCoupledSoluteMassKilograms[speciesIndex]);
    }
    inventory.totalCoupledSystemMassKilograms = world::combined(totalSystemSum);
    return inventory;
}

bool verifyCoupledDaytimeMassConservation(const CoupledDaytimeMassInventory& inventoryBefore,
                                          const CoupledDaytimeMassInventory& inventoryAfter,
                                          const CoupledDaytimeBoundaryFluxes& stepBoundaryFluxes,
                                          const CoupledDaytimePhaseTransfers& internalPhaseTransfers,
                                          double relativeTolerance, double& maximumRelativeErrorOut,
                                          double& absoluteTotalResidualKilogramsOut) noexcept {
    if (inventoryBefore.hasInvalidCarrierFluidRowIndex || inventoryAfter.hasInvalidCarrierFluidRowIndex) {
        maximumRelativeErrorOut = 1.0;
        absoluteTotalResidualKilogramsOut = 0.0;
        return false;
    }

    PoolConservationAccumulator accumulator{
        .relativeTolerance = std::max(relativeTolerance, 0.0),
    };
    const auto& baseTransfers = internalPhaseTransfers.baseTransfers;

    // 1. Combined solid constituent balance.
    world::CompensatedSum expectedSolidDelta{};
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.weatheredExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.landslideExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.aeolianExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.impactorEscapeSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.ballisticExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, baseTransfers.solidifiedCarrierFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        world::accumulate(expectedSolidDelta, baseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta, baseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta, -baseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
    }
    (void)accumulator.evaluate(inventoryBefore.totalCoupledSolidMassKilograms,
                               inventoryAfter.totalCoupledSolidMassKilograms, world::combined(expectedSolidDelta));

    // 2. Combined fluid balance and independent per-carrier-fluid-row balances (0..3) blocking fluid transmutation.
    world::CompensatedSum expectedFluidDelta{};
    world::accumulate(expectedFluidDelta, stepBoundaryFluxes.rainfallInflowCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, stepBoundaryFluxes.continuumRechargeInflowCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, stepBoundaryFluxes.surfaceFlowOpenBoundaryFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.uncoupledSurfaceRunoffFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.externalSeepageOutflowFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.evaporatedCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.weatheredExportCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.landslideExportCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.aeolianExportCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.impactorEscapeCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.ballisticExportCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -baseTransfers.solidifiedCarrierFluidMassKilograms);
    (void)accumulator.evaluate(inventoryBefore.totalCoupledFluidMassKilograms,
                               inventoryAfter.totalCoupledFluidMassKilograms, world::combined(expectedFluidDelta));

    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        world::CompensatedSum expectedRowDelta{};
        world::accumulate(expectedRowDelta, stepBoundaryFluxes.rainfallInflowFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta,
                          stepBoundaryFluxes.continuumRechargeInflowFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta,
                          stepBoundaryFluxes.surfaceFlowOpenBoundaryFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta,
                          -stepBoundaryFluxes.uncoupledSurfaceRunoffFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta,
                          -stepBoundaryFluxes.externalSeepageOutflowFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.evaporatedFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.weatheredExportFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.landslideExportFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.aeolianExportFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.impactorEscapeFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -stepBoundaryFluxes.ballisticExportFluidMassByRowKilograms[rowIndex]);
        world::accumulate(expectedRowDelta, -internalPhaseTransfers.solidifiedCarrierFluidMassByRowKilograms[rowIndex]);
        (void)accumulator.evaluate(inventoryBefore.totalCoupledFluidMassByRowKilograms[rowIndex],
                                   inventoryAfter.totalCoupledFluidMassByRowKilograms[rowIndex],
                                   world::combined(expectedRowDelta));
    }

    // 3. Individual dissolved solute species balances + total system sum.
    world::CompensatedSum expectedTotalDelta{};
    world::accumulate(expectedTotalDelta, world::combined(expectedSolidDelta));
    world::accumulate(expectedTotalDelta, world::combined(expectedFluidDelta));

    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        world::CompensatedSum expectedSpeciesDelta{};
        world::accumulate(expectedSpeciesDelta, stepBoundaryFluxes.rainfallInflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          stepBoundaryFluxes.continuumRechargeInflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          stepBoundaryFluxes.surfaceFlowOpenBoundarySoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          -stepBoundaryFluxes.uncoupledSurfaceRunoffSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          -stepBoundaryFluxes.externalSeepageOutflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.weatheredExportSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.landslideExportSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.aeolianExportSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.impactorEscapeSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.ballisticExportSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -baseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, baseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -baseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);

        const double speciesDeltaValue = world::combined(expectedSpeciesDelta);
        (void)accumulator.evaluate(inventoryBefore.totalCoupledSoluteMassKilograms[speciesIndex],
                                   inventoryAfter.totalCoupledSoluteMassKilograms[speciesIndex], speciesDeltaValue);
        world::accumulate(expectedTotalDelta, speciesDeltaValue);
    }

    // 4. Total coupled system mass balance.
    absoluteTotalResidualKilogramsOut =
        accumulator.evaluate(inventoryBefore.totalCoupledSystemMassKilograms,
                             inventoryAfter.totalCoupledSystemMassKilograms, world::combined(expectedTotalDelta));
    maximumRelativeErrorOut = accumulator.maximumRelativeError;
    return accumulator.allPoolsConserved;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
