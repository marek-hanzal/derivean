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
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            inventory.surfaceFlowSoluteMassKilograms[speciesIndex] = world::combined(surfaceSoluteSums[speciesIndex]);
        }
    }

    inventory.totalCoupledSolidMassKilograms =
        inventory.stratifiedInventory.totalSolidMassKilograms + inventory.surfaceFlowAccretedSolidMassKilograms;
    inventory.totalCoupledFluidMassKilograms =
        inventory.stratifiedInventory.totalCarrierFluidMassKilograms + inventory.surfaceFlowMobileFluidMassKilograms;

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

void accumulateCoupledDaytimeBoundaryFluxes(CoupledDaytimeBoundaryFluxes& cumulative,
                                            const CoupledDaytimeBoundaryFluxes& stepFluxes) noexcept {
    cumulative.rainfallInflowCarrierFluidMassKilograms += stepFluxes.rainfallInflowCarrierFluidMassKilograms;
    cumulative.uncoupledSurfaceRunoffFluidMassKilograms += stepFluxes.uncoupledSurfaceRunoffFluidMassKilograms;
    cumulative.externalSeepageOutflowFluidMassKilograms += stepFluxes.externalSeepageOutflowFluidMassKilograms;
    cumulative.evaporatedCarrierFluidMassKilograms += stepFluxes.evaporatedCarrierFluidMassKilograms;
    cumulative.weatheredExportSolidMassKilograms += stepFluxes.weatheredExportSolidMassKilograms;
    cumulative.weatheredExportCarrierFluidMassKilograms += stepFluxes.weatheredExportCarrierFluidMassKilograms;
    cumulative.landslideExportSolidMassKilograms += stepFluxes.landslideExportSolidMassKilograms;
    cumulative.landslideExportCarrierFluidMassKilograms += stepFluxes.landslideExportCarrierFluidMassKilograms;
    cumulative.aeolianExportSolidMassKilograms += stepFluxes.aeolianExportSolidMassKilograms;
    cumulative.aeolianExportCarrierFluidMassKilograms += stepFluxes.aeolianExportCarrierFluidMassKilograms;
    cumulative.impactorEscapeSolidMassKilograms += stepFluxes.impactorEscapeSolidMassKilograms;
    cumulative.impactorEscapeCarrierFluidMassKilograms += stepFluxes.impactorEscapeCarrierFluidMassKilograms;
    cumulative.ballisticExportSolidMassKilograms += stepFluxes.ballisticExportSolidMassKilograms;
    cumulative.ballisticExportCarrierFluidMassKilograms += stepFluxes.ballisticExportCarrierFluidMassKilograms;
    cumulative.continuumRechargeInflowCarrierFluidMassKilograms +=
        stepFluxes.continuumRechargeInflowCarrierFluidMassKilograms;
    cumulative.surfaceFlowOpenBoundaryFluidMassKilograms += stepFluxes.surfaceFlowOpenBoundaryFluidMassKilograms;

    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        cumulative.rainfallInflowSoluteMassKilograms[speciesIndex] +=
            stepFluxes.rainfallInflowSoluteMassKilograms[speciesIndex];
        cumulative.uncoupledSurfaceRunoffSoluteMassKilograms[speciesIndex] +=
            stepFluxes.uncoupledSurfaceRunoffSoluteMassKilograms[speciesIndex];
        cumulative.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            stepFluxes.externalSeepageOutflowSoluteMassKilograms[speciesIndex];
        cumulative.weatheredExportSoluteMassKilograms[speciesIndex] +=
            stepFluxes.weatheredExportSoluteMassKilograms[speciesIndex];
        cumulative.landslideExportSoluteMassKilograms[speciesIndex] +=
            stepFluxes.landslideExportSoluteMassKilograms[speciesIndex];
        cumulative.aeolianExportSoluteMassKilograms[speciesIndex] +=
            stepFluxes.aeolianExportSoluteMassKilograms[speciesIndex];
        cumulative.impactorEscapeSoluteMassKilograms[speciesIndex] +=
            stepFluxes.impactorEscapeSoluteMassKilograms[speciesIndex];
        cumulative.ballisticExportSoluteMassKilograms[speciesIndex] +=
            stepFluxes.ballisticExportSoluteMassKilograms[speciesIndex];
        cumulative.continuumRechargeInflowSoluteMassKilograms[speciesIndex] +=
            stepFluxes.continuumRechargeInflowSoluteMassKilograms[speciesIndex];
        cumulative.surfaceFlowOpenBoundarySoluteMassKilograms[speciesIndex] +=
            stepFluxes.surfaceFlowOpenBoundarySoluteMassKilograms[speciesIndex];
    }
}

void appendStratifiedContinuumBoundaryFluxes(
    CoupledDaytimeBoundaryFluxes& coupledFluxesInOut,
    const stratifiedContinuum::StratifiedVolumeBoundaryFluxes& continuumFluxes) noexcept {
    coupledFluxesInOut.continuumRechargeInflowCarrierFluidMassKilograms +=
        continuumFluxes.rechargeInflowCarrierFluidMassKilograms;
    coupledFluxesInOut.externalSeepageOutflowFluidMassKilograms +=
        continuumFluxes.seepageOutflowCarrierFluidMassKilograms;
    coupledFluxesInOut.evaporatedCarrierFluidMassKilograms += continuumFluxes.evaporatedCarrierFluidMassKilograms;
    coupledFluxesInOut.weatheredExportSolidMassKilograms += continuumFluxes.weatheredExportSolidMassKilograms;
    coupledFluxesInOut.weatheredExportCarrierFluidMassKilograms +=
        continuumFluxes.weatheredExportCarrierFluidMassKilograms;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        coupledFluxesInOut.continuumRechargeInflowSoluteMassKilograms[speciesIndex] +=
            continuumFluxes.rechargeInflowSoluteMassKilograms[speciesIndex];
        coupledFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            continuumFluxes.seepageOutflowSoluteMassKilograms[speciesIndex];
        coupledFluxesInOut.weatheredExportSoluteMassKilograms[speciesIndex] +=
            continuumFluxes.weatheredExportSoluteMassKilograms[speciesIndex];
    }
}

bool verifyCoupledDaytimeMassConservation(
    const CoupledDaytimeMassInventory& inventoryBefore, const CoupledDaytimeMassInventory& inventoryAfter,
    const CoupledDaytimeBoundaryFluxes& stepBoundaryFluxes,
    const stratifiedContinuum::StratifiedInternalPhaseTransfers& internalPhaseTransfers, double relativeTolerance,
    double& maximumRelativeErrorOut, double& absoluteTotalResidualKilogramsOut) noexcept {
    PoolConservationAccumulator accumulator{
        .relativeTolerance = std::max(relativeTolerance, 0.0),
    };

    // 1. Combined solid constituent balance.
    world::CompensatedSum expectedSolidDelta{};
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.weatheredExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.landslideExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.aeolianExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.impactorEscapeSolidMassKilograms);
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.ballisticExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, internalPhaseTransfers.solidifiedCarrierFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        world::accumulate(expectedSolidDelta, internalPhaseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta,
                          internalPhaseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta,
                          -internalPhaseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
    }
    (void)accumulator.evaluate(inventoryBefore.totalCoupledSolidMassKilograms,
                               inventoryAfter.totalCoupledSolidMassKilograms, world::combined(expectedSolidDelta));

    // 2. Combined fluid constituent balance (StratifiedMatterVolume carrier fluid + SurfaceFlowState mobile fluid).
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
    world::accumulate(expectedFluidDelta, -internalPhaseTransfers.solidifiedCarrierFluidMassKilograms);
    (void)accumulator.evaluate(inventoryBefore.totalCoupledFluidMassKilograms,
                               inventoryAfter.totalCoupledFluidMassKilograms, world::combined(expectedFluidDelta));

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
        world::accumulate(expectedSpeciesDelta, -internalPhaseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          internalPhaseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          -internalPhaseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);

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
