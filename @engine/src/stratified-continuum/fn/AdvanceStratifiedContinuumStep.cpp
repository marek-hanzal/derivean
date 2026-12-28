#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"

#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"
#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"
#include "stratified-continuum/fn/ApplyStressWeatheringAndCollapse.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>

namespace derivean::engine::stratifiedContinuum {

StratifiedEvolutionStepReport advanceStratifiedContinuumStepOnCandidate(
    StratifiedMatterVolume& candidateVolume, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters) {
    StratifiedEvolutionStepReport report{};
    report.inventoryBefore = computeStratifiedVolumeMassInventory(candidateVolume);
    report.inventoryAfter = report.inventoryBefore;

    if (!std::isfinite(parameters.stepDeltaSeconds) || parameters.stepDeltaSeconds < 0.0 ||
        !std::isfinite(parameters.conservationRelativeTolerance) || parameters.conservationRelativeTolerance < 0.0) {
        report.stepAccepted = false;
        return report;
    }
    if (parameters.stepDeltaSeconds == 0.0 || candidateVolume.spans.empty()) {
        report.stepAccepted = true;
        return report;
    }

    StratifiedVolumeMassInventory stageInventoryBefore = report.inventoryBefore;
    bool allSubstagesConserved = true;
    double maximumSubstepRelativeError = 0.0;

    const auto checkSubstageConservation = [&](const StratifiedVolumeBoundaryFluxes& stageFluxes,
                                               const StratifiedInternalPhaseTransfers& stagePhaseTransfers) {
        const StratifiedVolumeMassInventory stageInventoryAfter = computeStratifiedVolumeMassInventory(candidateVolume);
        double stageRelativeError = 0.0;
        double stageResidualKilograms = 0.0;
        const bool conserved = verifyStratifiedStepMassConservation(
            stageInventoryBefore, stageInventoryAfter, stageFluxes, stagePhaseTransfers,
            parameters.conservationRelativeTolerance, stageRelativeError, stageResidualKilograms);
        maximumSubstepRelativeError = std::max(maximumSubstepRelativeError, stageRelativeError);
        allSubstagesConserved = allSubstagesConserved && conserved;
        accumulateBoundaryFluxes(report.stepBoundaryFluxes, stageFluxes);
        accumulateInternalPhaseTransfers(report.stepInternalPhaseTransfers, stagePhaseTransfers);
        stageInventoryBefore = stageInventoryAfter;
    };

    // Stage 1: Darcy-Richards unsaturated percolation, capillary imbibition, lateral seepage, and thermal freezing.
    if (parameters.enablePercolationAndImbibition || parameters.enablePoreFluidSolidification) {
        const std::uint32_t substepCount = std::max<std::uint32_t>(parameters.percolationSubstepCount, 1U);
        const double substepDeltaSeconds = parameters.stepDeltaSeconds / static_cast<double>(substepCount);
        for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
            StratifiedVolumeBoundaryFluxes substepFluxes{};
            StratifiedInternalPhaseTransfers substepTransfers{};
            advanceUnsaturatedPercolationSubstep(candidateVolume, catalog, parameters, substepDeltaSeconds,
                                                 substepFluxes, substepTransfers);
            checkSubstageConservation(substepFluxes, substepTransfers);
        }
    }

    // Stage 2: Steefel & Lasaga (1994) reactive dissolution, diagenetic cementation, and percolation void opening.
    if (parameters.enableReactiveMineralTransfer) {
        StratifiedVolumeBoundaryFluxes reactionFluxes{};
        StratifiedInternalPhaseTransfers reactionTransfers{};
        advanceReactiveMineralTransfer(candidateVolume, catalog, parameters, parameters.stepDeltaSeconds,
                                       reactionFluxes, reactionTransfers, report.openedVoidSpanCount);
        checkSubstageConservation(reactionFluxes, reactionTransfers);
    }

    // Stage 3: Overburden, directional support distances, compressive load-arching, weathering, and collapse.
    if (parameters.enableStressControlledWeathering || parameters.enableOverhangCollapse) {
        const std::vector<StratifiedSpanStressSummary> stressSummaries =
            evaluateStratifiedStressField(candidateVolume, catalog, parameters);
        StratifiedVolumeBoundaryFluxes mechanicalFluxes{};
        bool anyMechanicalMutation = false;
        applyStressControlledWeatheringAndCollapse(candidateVolume, stressSummaries, catalog, parameters,
                                                   parameters.stepDeltaSeconds, mechanicalFluxes,
                                                   report.collapsedSpanCount, &anyMechanicalMutation);
        checkSubstageConservation(mechanicalFluxes, StratifiedInternalPhaseTransfers{});
        if (anyMechanicalMutation) {
            (void)evaluateStratifiedStressField(candidateVolume, catalog, parameters);
        }
    }

    report.inventoryAfter = stageInventoryBefore;
    report.maximumSubstepRelativeMassError = maximumSubstepRelativeError;
    report.solidifiedCarrierFluidMassKilograms = report.stepInternalPhaseTransfers.solidifiedCarrierFluidMassKilograms;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        report.netDissolvedSolidMassKilograms +=
            report.stepInternalPhaseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex];
        report.netPrecipitatedSolidMassKilograms +=
            report.stepInternalPhaseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex];
    }

    double fullIntervalRelativeError = 0.0;
    double fullIntervalResidualKilograms = 0.0;
    const bool fullIntervalConserved = verifyStratifiedStepMassConservation(
        report.inventoryBefore, report.inventoryAfter, report.stepBoundaryFluxes, report.stepInternalPhaseTransfers,
        parameters.conservationRelativeTolerance, fullIntervalRelativeError, fullIntervalResidualKilograms);
    report.maximumRelativeMassError = fullIntervalRelativeError;
    report.absoluteTotalMassResidualKilograms = fullIntervalResidualKilograms;

    if (!allSubstagesConserved || !fullIntervalConserved) {
        report.stepAccepted = false;
        report.inventoryAfter = report.inventoryBefore;
        return report;
    }

    accumulateBoundaryFluxes(candidateVolume.cumulativeBoundaryFluxes, report.stepBoundaryFluxes);
    report.stepAccepted = true;
    return report;
}

StratifiedEvolutionStepReport advanceStratifiedContinuumStep(StratifiedMatterVolume& volume,
                                                             const StratifiedContinuumMaterialCatalog& catalog,
                                                             const StratifiedEvolutionParameters& parameters) {
    if (!std::isfinite(parameters.stepDeltaSeconds) || parameters.stepDeltaSeconds < 0.0 ||
        !std::isfinite(parameters.conservationRelativeTolerance) || parameters.conservationRelativeTolerance < 0.0 ||
        parameters.stepDeltaSeconds == 0.0 || volume.spans.empty()) {
        return advanceStratifiedContinuumStepOnCandidate(volume, catalog, parameters);
    }

    StratifiedMatterVolume candidateVolume = volume;
    StratifiedEvolutionStepReport report =
        advanceStratifiedContinuumStepOnCandidate(candidateVolume, catalog, parameters);
    if (report.stepAccepted) {
        volume = std::move(candidateVolume);
    }
    return report;
}

} // namespace derivean::engine::stratifiedContinuum
