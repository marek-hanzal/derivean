#include "stratified-daytime-coupling/fn/AdvanceStratifiedDaytimeStep.hpp"

#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"
#include "stratified-daytime-coupling/fn/AerodynamicSpanDeflation.hpp"
#include "stratified-daytime-coupling/fn/CoseismicSpanLoading.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/ImpactorSpanExcavation.hpp"
#include "stratified-daytime-coupling/fn/InternalCoupledSurfaceFlowStep.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"
#include "stratified-daytime-coupling/fn/PorousSurfaceFlowCoupling.hpp"
#include "stratified-daytime-coupling/fn/StratifiedDirtyRegionTracker.hpp"
#include "stratified-daytime-coupling/fn/VerifyCoupledDaytimeConservation.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

StratifiedDaytimeStepReport advanceStratifiedDaytimeCouplingStep(StratifiedMatterVolume& volume,
                                                                 const StratifiedContinuumMaterialCatalog& catalog,
                                                                 CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                                                 const StratifiedDaytimeStepParameters& parameters) {
    StratifiedDaytimeStepReport report{};
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();
    report.inventoryBefore = computeCoupledDaytimeMassInventory(volume, hasValidFlow ? surfaceFlowTarget : nullptr);
    report.inventoryAfter = report.inventoryBefore;

    if (!std::isfinite(parameters.stepDeltaSeconds) || parameters.stepDeltaSeconds < 0.0 ||
        !std::isfinite(parameters.conservationRelativeTolerance) || parameters.conservationRelativeTolerance < 0.0 ||
        report.inventoryBefore.hasInvalidCarrierFluidRowIndex) {
        report.stepAccepted = false;
        return report;
    }
    if (parameters.stepDeltaSeconds == 0.0 || volume.spans.empty()) {
        report.stepAccepted = true;
        return report;
    }

    StratifiedMatterVolume candidateVolume = volume;
    simulation::surfaceFlow::SurfaceFlowState candidateFlowState{};
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> candidateFlowSolutes{};
    std::vector<double> candidateWithdrawnByCell{};
    std::vector<double> candidateDepositedByCell{};
    CoupledSurfaceFlowTarget candidateFlowTarget{};
    CoupledSurfaceFlowTarget* candidateFlowPointer = nullptr;
    if (hasValidFlow) {
        candidateFlowState = *surfaceFlowTarget->state;
        candidateFlowTarget = *surfaceFlowTarget;
        candidateFlowTarget.state = &candidateFlowState;
        candidateFlowTarget.localPatch = nullptr;
        if (surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr) {
            candidateFlowSolutes = *surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter;
            candidateFlowTarget.cellDissolvedSoluteMassKilogramsPerSquareMeter = &candidateFlowSolutes;
        }
        if (surfaceFlowTarget->perCellWithdrawnFluidMassKilograms != nullptr) {
            candidateWithdrawnByCell = *surfaceFlowTarget->perCellWithdrawnFluidMassKilograms;
            candidateFlowTarget.perCellWithdrawnFluidMassKilograms = &candidateWithdrawnByCell;
        }
        if (surfaceFlowTarget->perCellDepositedFluidMassKilograms != nullptr) {
            candidateDepositedByCell = *surfaceFlowTarget->perCellDepositedFluidMassKilograms;
            candidateFlowTarget.perCellDepositedFluidMassKilograms = &candidateDepositedByCell;
        }
        candidateFlowPointer = &candidateFlowTarget;
    }

    CoupledDaytimeMassInventory stageInventoryBefore = report.inventoryBefore;
    bool allSubstagesConserved = true;
    double maximumSubstepRelativeError = 0.0;

    const auto checkSubstage = [&](const CoupledDaytimeBoundaryFluxes& stageFluxes,
                                   const CoupledDaytimePhaseTransfers& stagePhaseTransfers,
                                   const CoupledDaytimeMassInventory* precomputedAfter = nullptr) {
        const CoupledDaytimeMassInventory stageInventoryAfter =
            precomputedAfter != nullptr ? *precomputedAfter
                                        : computeCoupledDaytimeMassInventory(candidateVolume, candidateFlowPointer);
        double stageRelativeError = 0.0;
        double stageResidualKilograms = 0.0;
        const bool conserved = verifyCoupledDaytimeMassConservation(
            stageInventoryBefore, stageInventoryAfter, stageFluxes, stagePhaseTransfers,
            parameters.conservationRelativeTolerance, stageRelativeError, stageResidualKilograms);
        maximumSubstepRelativeError = std::max(maximumSubstepRelativeError, stageRelativeError);
        allSubstagesConserved = allSubstagesConserved && conserved;
        accumulateCoupledDaytimeBoundaryFluxes(report.stepBoundaryFluxes, stageFluxes);
        accumulateCoupledDaytimePhaseTransfers(report.stepInternalPhaseTransfers, stagePhaseTransfers);
        stageInventoryBefore = stageInventoryAfter;
    };

    if (parameters.enablePorousSurfaceCoupling) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        CoupledDaytimePhaseTransfers stageTransfers{};
        PorousSurfaceCouplingDiagnostics couplingDiagnostics{};
        advancePorousSurfaceFlowCoupling(candidateVolume, catalog, candidateFlowPointer,
                                         parameters.porousSurfaceCoupling, parameters.stepDeltaSeconds,
                                         parameters.workQueue, stageFluxes, stageTransfers, couplingDiagnostics);
        report.infiltratedRainfallFluidMassKilograms = couplingDiagnostics.infiltratedRainfallFluidMassKilograms;
        report.infiltratedSurfaceFlowFluidMassKilograms = couplingDiagnostics.infiltratedSurfaceFlowFluidMassKilograms;
        report.lateralBankImbibedFluidMassKilograms = couplingDiagnostics.lateralBankImbibedFluidMassKilograms;
        report.springDischargedFluidMassKilograms = couplingDiagnostics.springDischargedFluidMassKilograms;
        report.springMouthPrecipitatedSolidMassKilograms =
            couplingDiagnostics.springMouthPrecipitatedSolidMassKilograms;
        report.springMouthSolidifiedFluidMassKilograms = couplingDiagnostics.springMouthSolidifiedFluidMassKilograms;
        checkSubstage(stageFluxes, stageTransfers);
    }
    if (parameters.enableSubsurfaceContinuumStep) {
        StratifiedEvolutionParameters continuumParameters = parameters.continuumEvolution;
        continuumParameters.stepDeltaSeconds = parameters.stepDeltaSeconds;
        continuumParameters.workQueue = parameters.workQueue;
        continuumParameters.conservationRelativeTolerance = parameters.conservationRelativeTolerance;
        if (parameters.enablePorousSurfaceCoupling) {
            continuumParameters.topSurfaceRechargeFluxMetersPerSecond = 0.0;
            continuumParameters.enableLateralSeepageOutflow = false;
        }
        CoupledDaytimeBoundaryFluxes continuumBoundaryFluxes{};
        CoupledDaytimePhaseTransfers continuumPhaseTransfers{};
        if (continuumParameters.enablePercolationAndImbibition) {
            detail::drainMultiFluidTraceFilmsAcrossVolume(
                candidateVolume, catalog, continuumParameters.topSurfaceRechargeCarrierFluidRowIndex,
                continuumParameters.topSurfaceRechargeFluxMetersPerSecond > 0.0, continuumBoundaryFluxes);
        }
        const CoupledDaytimeMassInventory preContinuumInventory =
            computeCoupledDaytimeMassInventory(candidateVolume, candidateFlowPointer);
        const StratifiedEvolutionStepReport continuumReport =
            advanceStratifiedContinuumStepOnCandidate(candidateVolume, catalog, continuumParameters);
        const CoupledDaytimeMassInventory postContinuumInventory =
            computeCoupledDaytimeMassInventory(candidateVolume, candidateFlowPointer);
        const bool continuumRowBalancesValid = appendStratifiedContinuumStepBalances(
            preContinuumInventory, postContinuumInventory, catalog,
            continuumParameters.topSurfaceRechargeCarrierFluidRowIndex, continuumReport.stepBoundaryFluxes,
            continuumReport.stepInternalPhaseTransfers, parameters.conservationRelativeTolerance,
            continuumBoundaryFluxes, continuumPhaseTransfers);
        allSubstagesConserved = allSubstagesConserved && continuumReport.stepAccepted && continuumRowBalancesValid;
        checkSubstage(continuumBoundaryFluxes, continuumPhaseTransfers, &postContinuumInventory);
    }
    if (parameters.coseismicLoading.enableCoseismicLoading) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        CoseismicSpanLoadingDiagnostics seismicDiagnostics{};
        CoseismicLoadingForcing stageSeismicForcing = parameters.coseismicLoading;
        stageSeismicForcing.synchronizeCoupledSurfaceFlowBeds = false;
        applyCoseismicSpanLoading(candidateVolume, catalog, candidateFlowPointer, stageSeismicForcing,
                                  parameters.workQueue, stageFluxes, seismicDiagnostics);
        report.coseismicCollapsedSpanCount = seismicDiagnostics.collapsedSpanCount;
        report.coseismicFracturedSpanCount = seismicDiagnostics.fracturedSpanCount;
        report.collapsedDebrisRecords = std::move(seismicDiagnostics.collapsedDebrisRecords);
        checkSubstage(stageFluxes, CoupledDaytimePhaseTransfers{});
    }
    if (parameters.slopeInstability.enableSlopeInstability) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        SlopeInstabilityDiagnostics slopeDiagnostics{};
        SlopeInstabilityParameters stageSlopeParameters = parameters.slopeInstability;
        stageSlopeParameters.synchronizeCoupledSurfaceFlowBeds = false;
        applyPorePressureSlopeInstability(candidateVolume, catalog, candidateFlowPointer, stageSlopeParameters,
                                          &parameters.coseismicLoading, parameters.workQueue, stageFluxes,
                                          slopeDiagnostics);
        report.landslideDetachedColumnCount = slopeDiagnostics.detachedColumnCount;
        report.landslideMovedSolidMassKilograms = slopeDiagnostics.movedSolidMassKilograms;
        report.minimumSlopeFactorOfSafety = slopeDiagnostics.minimumFactorOfSafety;
        checkSubstage(stageFluxes, CoupledDaytimePhaseTransfers{});
    }
    if (parameters.aerodynamicDeflation.enableAerodynamicDeflation) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        AerodynamicDeflationDiagnostics deflationDiagnostics{};
        AerodynamicDeflationForcing stageDeflationForcing = parameters.aerodynamicDeflation;
        stageDeflationForcing.synchronizeCoupledSurfaceFlowBeds = false;
        applyAerodynamicSpanDeflation(candidateVolume, catalog, candidateFlowPointer, stageDeflationForcing,
                                      parameters.stepDeltaSeconds, parameters.workQueue, stageFluxes,
                                      deflationDiagnostics);
        report.aerodynamicDeflatedSolidMassKilograms = deflationDiagnostics.deflatedSolidMassKilograms;
        checkSubstage(stageFluxes, CoupledDaytimePhaseTransfers{});
    }
    for (const auto& impactorSpecification : parameters.impactorExcavations) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        ImpactorExcavationDiagnostics impactorDiagnostics{};
        ImpactorExcavationSpecification stageImpactorSpecification = impactorSpecification;
        stageImpactorSpecification.synchronizeCoupledSurfaceFlowBeds = false;
        applyImpactorSpanExcavation(candidateVolume, catalog, candidateFlowPointer, stageImpactorSpecification,
                                    parameters.workQueue, stageFluxes, impactorDiagnostics);
        report.impactorExcavatedSolidMassKilograms += impactorDiagnostics.excavatedSolidMassKilograms;
        report.impactorDepositedRimSolidMassKilograms += impactorDiagnostics.depositedRimSolidMassKilograms;
        checkSubstage(stageFluxes, CoupledDaytimePhaseTransfers{});
    }
    if (candidateFlowPointer != nullptr) {
        synchronizeSurfaceFlowBedElevationDeltas(volume, candidateVolume, candidateFlowPointer);
    }
    if (parameters.advanceCoupledSurfaceFlow && candidateFlowPointer != nullptr) {
        CoupledDaytimeBoundaryFluxes stageFluxes{};
        CoupledDaytimePhaseTransfers stageTransfers{};
        const bool flowSucceeded = detail::advanceCoupledSurfaceFlowHydrodynamics(
            *candidateFlowPointer, parameters.stepDeltaSeconds, parameters.surfaceFlowSubstepCount,
            parameters.workQueue, stageFluxes, stageTransfers, report.surfaceFlowLedger);
        allSubstagesConserved = allSubstagesConserved && flowSucceeded;
        checkSubstage(stageFluxes, stageTransfers);
    }

    report.inventoryAfter = stageInventoryBefore;
    report.maximumSubstepRelativeMassError = maximumSubstepRelativeError;

    double fullIntervalRelativeError = 0.0;
    double fullIntervalResidualKilograms = 0.0;
    const bool fullIntervalConserved = verifyCoupledDaytimeMassConservation(
        report.inventoryBefore, report.inventoryAfter, report.stepBoundaryFluxes, report.stepInternalPhaseTransfers,
        parameters.conservationRelativeTolerance, fullIntervalRelativeError, fullIntervalResidualKilograms);
    report.maximumRelativeMassError = fullIntervalRelativeError;
    report.absoluteTotalMassResidualKilograms = fullIntervalResidualKilograms;

    if (!allSubstagesConserved || !fullIntervalConserved) {
        report.stepAccepted = false;
        report.inventoryAfter = report.inventoryBefore;
        return report;
    }

    report.dirtyRegionMask =
        buildStratifiedDirtyRegionMask(volume, candidateVolume, parameters.dirtyVolumetricBrickEdgeMeters,
                                       parameters.dirtyCollisionTileEdgeMeters, parameters.workQueue);
    volume = std::move(candidateVolume);
    if (hasValidFlow) {
        *surfaceFlowTarget->state = std::move(candidateFlowState);
        if (surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr) {
            *surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter = std::move(candidateFlowSolutes);
        }
        if (surfaceFlowTarget->perCellWithdrawnFluidMassKilograms != nullptr) {
            *surfaceFlowTarget->perCellWithdrawnFluidMassKilograms = std::move(candidateWithdrawnByCell);
        }
        if (surfaceFlowTarget->perCellDepositedFluidMassKilograms != nullptr) {
            *surfaceFlowTarget->perCellDepositedFluidMassKilograms = std::move(candidateDepositedByCell);
        }
        if (surfaceFlowTarget->localPatch != nullptr) {
            std::uint32_t wetCellCount = 0U;
            for (const auto& cell : surfaceFlowTarget->state->cells) {
                if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                    ++wetCellCount;
                }
            }
            surfaceFlowTarget->localPatch->wetCellCount = wetCellCount;
            surfaceFlowTarget->localPatch->hasActiveMobileFlow = (wetCellCount > 0U);
        }
    }
    report.stepAccepted = true;
    return report;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
