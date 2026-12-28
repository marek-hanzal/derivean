#include "stratified-daytime-coupling/fn/VerifyCoupledDaytimeConservation.hpp"

#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedDaytimeCoupling {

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

    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        cumulative.rainfallInflowFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.rainfallInflowFluidMassByRowKilograms[rowIndex];
        cumulative.uncoupledSurfaceRunoffFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.uncoupledSurfaceRunoffFluidMassByRowKilograms[rowIndex];
        cumulative.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.externalSeepageOutflowFluidMassByRowKilograms[rowIndex];
        cumulative.evaporatedFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.evaporatedFluidMassByRowKilograms[rowIndex];
        cumulative.weatheredExportFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.weatheredExportFluidMassByRowKilograms[rowIndex];
        cumulative.landslideExportFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.landslideExportFluidMassByRowKilograms[rowIndex];
        cumulative.aeolianExportFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.aeolianExportFluidMassByRowKilograms[rowIndex];
        cumulative.impactorEscapeFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.impactorEscapeFluidMassByRowKilograms[rowIndex];
        cumulative.ballisticExportFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.ballisticExportFluidMassByRowKilograms[rowIndex];
        cumulative.continuumRechargeInflowFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.continuumRechargeInflowFluidMassByRowKilograms[rowIndex];
        cumulative.surfaceFlowOpenBoundaryFluidMassByRowKilograms[rowIndex] +=
            stepFluxes.surfaceFlowOpenBoundaryFluidMassByRowKilograms[rowIndex];
    }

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

void accumulateCoupledDaytimePhaseTransfers(CoupledDaytimePhaseTransfers& cumulative,
                                            const CoupledDaytimePhaseTransfers& stepTransfers) noexcept {
    stratifiedContinuum::accumulateInternalPhaseTransfers(cumulative.baseTransfers, stepTransfers.baseTransfers);
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        cumulative.solidifiedCarrierFluidMassByRowKilograms[rowIndex] +=
            stepTransfers.solidifiedCarrierFluidMassByRowKilograms[rowIndex];
    }
}

bool appendStratifiedContinuumStepBalances(
    const CoupledDaytimeMassInventory& inventoryBefore, const CoupledDaytimeMassInventory& inventoryAfter,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, std::uint32_t rechargeCarrierFluidRowIndex,
    const stratifiedContinuum::StratifiedVolumeBoundaryFluxes& continuumFluxes,
    const stratifiedContinuum::StratifiedInternalPhaseTransfers& continuumPhaseTransfers, double relativeTolerance,
    CoupledDaytimeBoundaryFluxes& coupledFluxesInOut,
    CoupledDaytimePhaseTransfers& coupledPhaseTransfersInOut) noexcept {
    if (inventoryBefore.hasInvalidCarrierFluidRowIndex || inventoryAfter.hasInvalidCarrierFluidRowIndex ||
        rechargeCarrierFluidRowIndex >= stratifiedContinuum::maximumCarrierFluidRows) {
        return false;
    }

    coupledFluxesInOut.continuumRechargeInflowCarrierFluidMassKilograms +=
        continuumFluxes.rechargeInflowCarrierFluidMassKilograms;
    coupledFluxesInOut.continuumRechargeInflowFluidMassByRowKilograms[rechargeCarrierFluidRowIndex] +=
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
    stratifiedContinuum::accumulateInternalPhaseTransfers(coupledPhaseTransfersInOut.baseTransfers,
                                                          continuumPhaseTransfers);

    const double boundedTolerance = std::max(relativeTolerance, 0.0);
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> rawLossByRow{};
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> remainingLossByRow{};
    double totalRawPositiveLoss = 0.0;
    double totalSignificantLoss = 0.0;
    double solidifyingRowLossSum = 0.0;
    for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
        const double beforeWithRecharge =
            inventoryBefore.stratifiedCarrierFluidMassByRowKilograms[rowIndex] +
            (rowIndex == rechargeCarrierFluidRowIndex ? continuumFluxes.rechargeInflowCarrierFluidMassKilograms : 0.0);
        const double afterMass = inventoryAfter.stratifiedCarrierFluidMassByRowKilograms[rowIndex];
        const double rowLoss = beforeWithRecharge - afterMass;
        const double rowScale = std::max(
            {std::abs(beforeWithRecharge), std::abs(afterMass), defaultCoupledConservationAbsoluteFloorKilograms});
        if (!std::isfinite(rowLoss) || rowLoss < -(boundedTolerance * rowScale)) {
            return false;
        }
        const double nonNegativeLoss = std::max(0.0, rowLoss);
        rawLossByRow[rowIndex] = nonNegativeLoss;
        totalRawPositiveLoss += nonNegativeLoss;
        // Suppress sub-1e-13 floating-point rounding drift on large untouched pools so it cannot bias smaller rows.
        const double roundingNoiseFloor = 1.0e-13 * rowScale;
        remainingLossByRow[rowIndex] = (nonNegativeLoss > roundingNoiseFloor) ? nonNegativeLoss : 0.0;
        totalSignificantLoss += remainingLossByRow[rowIndex];
        if (rowIndex < catalog.activeCarrierFluidRowCount && catalog.carrierFluidRows[rowIndex].canSolidifyIntoMatrix) {
            solidifyingRowLossSum += remainingLossByRow[rowIndex];
        }
    }

    const double scalarSolidified = std::max(0.0, continuumPhaseTransfers.solidifiedCarrierFluidMassKilograms);
    const double scalarOutflows = std::max(0.0, continuumFluxes.seepageOutflowCarrierFluidMassKilograms) +
                                  std::max(0.0, continuumFluxes.evaporatedCarrierFluidMassKilograms) +
                                  std::max(0.0, continuumFluxes.weatheredExportCarrierFluidMassKilograms);
    const double expectedTotalLoss = scalarSolidified + scalarOutflows;
    const double totalInventoryFluidScale =
        std::max({inventoryBefore.stratifiedInventory.totalCarrierFluidMassKilograms,
                  inventoryAfter.stratifiedInventory.totalCarrierFluidMassKilograms, totalRawPositiveLoss,
                  expectedTotalLoss, defaultCoupledConservationAbsoluteFloorKilograms});
    if (std::abs(totalRawPositiveLoss - expectedTotalLoss) > boundedTolerance * totalInventoryFluidScale) {
        return false;
    }
    if (totalSignificantLoss <= 0.0 && totalRawPositiveLoss > 0.0 && expectedTotalLoss > 0.0) {
        remainingLossByRow = rawLossByRow;
        for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
            if (rowIndex < catalog.activeCarrierFluidRowCount &&
                catalog.carrierFluidRows[rowIndex].canSolidifyIntoMatrix) {
                solidifyingRowLossSum += remainingLossByRow[rowIndex];
            }
        }
    }

    if (scalarSolidified > 0.0) {
        if (solidifyingRowLossSum > 0.0) {
            for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
                if (rowIndex < catalog.activeCarrierFluidRowCount &&
                    catalog.carrierFluidRows[rowIndex].canSolidifyIntoMatrix && remainingLossByRow[rowIndex] > 0.0) {
                    const double share =
                        std::min(remainingLossByRow[rowIndex],
                                 scalarSolidified * (remainingLossByRow[rowIndex] / solidifyingRowLossSum));
                    coupledPhaseTransfersInOut.solidifiedCarrierFluidMassByRowKilograms[rowIndex] += share;
                    remainingLossByRow[rowIndex] -= share;
                }
            }
        } else {
            return false;
        }
    }

    double remainingOutflowLossSum = 0.0;
    for (const double residualLoss : remainingLossByRow) {
        remainingOutflowLossSum += residualLoss;
    }
    if (remainingOutflowLossSum > 0.0 && scalarOutflows > 0.0) {
        const double seepageWeight = continuumFluxes.seepageOutflowCarrierFluidMassKilograms / scalarOutflows;
        const double evaporatedWeight = continuumFluxes.evaporatedCarrierFluidMassKilograms / scalarOutflows;
        const double weatheredWeight = continuumFluxes.weatheredExportCarrierFluidMassKilograms / scalarOutflows;
        for (std::size_t rowIndex = 0U; rowIndex < stratifiedContinuum::maximumCarrierFluidRows; ++rowIndex) {
            const double rowOutflow = scalarOutflows * (remainingLossByRow[rowIndex] / remainingOutflowLossSum);
            coupledFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] += rowOutflow * seepageWeight;
            coupledFluxesInOut.evaporatedFluidMassByRowKilograms[rowIndex] += rowOutflow * evaporatedWeight;
            coupledFluxesInOut.weatheredExportFluidMassByRowKilograms[rowIndex] += rowOutflow * weatheredWeight;
        }
    }
    return true;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
