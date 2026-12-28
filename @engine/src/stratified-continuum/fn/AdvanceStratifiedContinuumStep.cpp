#include "stratified-continuum/fn/AdvanceStratifiedContinuumStep.hpp"

#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"
#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"
#include "stratified-continuum/fn/ApplyStressWeatheringAndCollapse.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

StratifiedEvolutionStepReport advanceStratifiedContinuumStep(StratifiedMatterVolume& volume,
                                                             const StratifiedContinuumMaterialCatalog& catalog,
                                                             const StratifiedEvolutionParameters& parameters) {
    StratifiedEvolutionStepReport report{};
    report.inventoryBefore = computeStratifiedVolumeMassInventory(volume);
    report.inventoryAfter = report.inventoryBefore;

    if (!std::isfinite(parameters.stepDeltaSeconds) || parameters.stepDeltaSeconds < 0.0 ||
        !std::isfinite(parameters.conservationRelativeTolerance) || parameters.conservationRelativeTolerance < 0.0) {
        report.stepAccepted = false;
        return report;
    }
    if (parameters.stepDeltaSeconds == 0.0 || volume.spans.empty()) {
        report.stepAccepted = true;
        return report;
    }

    StratifiedMatterVolume candidateVolume = volume;
    StratifiedVolumeMassInventory stageInventoryBefore = report.inventoryBefore;
    bool allSubstagesConserved = true;
    double maximumSubstepRelativeError = 0.0;

    const auto checkSubstageConservation = [&](const StratifiedVolumeBoundaryFluxes& stageFluxes) {
        const StratifiedVolumeMassInventory stageInventoryAfter = computeStratifiedVolumeMassInventory(candidateVolume);
        double stageRelativeError = 0.0;
        double stageResidualKilograms = 0.0;
        const bool conserved = verifyStratifiedStepMassConservation(
            stageInventoryBefore, stageInventoryAfter, stageFluxes, parameters.conservationRelativeTolerance,
            stageRelativeError, stageResidualKilograms);
        maximumSubstepRelativeError = std::max(maximumSubstepRelativeError, stageRelativeError);
        allSubstagesConserved = allSubstagesConserved && conserved;
        accumulateBoundaryFluxes(report.stepBoundaryFluxes, stageFluxes);
        stageInventoryBefore = stageInventoryAfter;
    };

    // Stage 1: Darcy-Richards unsaturated percolation, capillary imbibition, lateral seepage, and thermal freezing.
    if (parameters.enablePercolationAndImbibition || parameters.enablePoreFluidSolidification) {
        const std::uint32_t substepCount = std::max<std::uint32_t>(parameters.percolationSubstepCount, 1U);
        const double substepDeltaSeconds = parameters.stepDeltaSeconds / static_cast<double>(substepCount);
        for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
            StratifiedVolumeBoundaryFluxes substepFluxes{};
            advanceUnsaturatedPercolationSubstep(candidateVolume, catalog, parameters, substepDeltaSeconds,
                                                 substepFluxes, report.solidifiedCarrierFluidMassKilograms);
            checkSubstageConservation(substepFluxes);
        }
    }

    // Stage 2: Steefel & Lasaga (1994) reactive dissolution, diagenetic cementation, and percolation void opening.
    if (parameters.enableReactiveMineralTransfer) {
        StratifiedVolumeBoundaryFluxes reactionFluxes{};
        advanceReactiveMineralTransfer(candidateVolume, catalog, parameters, parameters.stepDeltaSeconds,
                                       reactionFluxes, report.openedVoidSpanCount,
                                       report.netDissolvedSolidMassKilograms, report.netPrecipitatedSolidMassKilograms);
        checkSubstageConservation(reactionFluxes);
    }

    // Stage 3: Overburden, directional support distances, compressive load-arching, weathering, and collapse.
    if (parameters.enableStressControlledWeathering || parameters.enableOverhangCollapse) {
        const std::vector<StratifiedSpanStressSummary> stressSummaries =
            evaluateStratifiedStressField(candidateVolume, catalog, parameters);
        StratifiedVolumeBoundaryFluxes mechanicalFluxes{};
        applyStressControlledWeatheringAndCollapse(candidateVolume, stressSummaries, catalog, parameters,
                                                   parameters.stepDeltaSeconds, mechanicalFluxes,
                                                   report.collapsedSpanCount);
        checkSubstageConservation(mechanicalFluxes);
        // Refresh post-collapse stress field so committed spans carry up-to-date compressive/tensile readings.
        (void)evaluateStratifiedStressField(candidateVolume, catalog, parameters);
    }

    report.inventoryAfter = stageInventoryBefore;
    report.maximumSubstepRelativeMassError = maximumSubstepRelativeError;

    double fullIntervalRelativeError = 0.0;
    double fullIntervalResidualKilograms = 0.0;
    const bool fullIntervalConserved = verifyStratifiedStepMassConservation(
        report.inventoryBefore, report.inventoryAfter, report.stepBoundaryFluxes,
        parameters.conservationRelativeTolerance, fullIntervalRelativeError, fullIntervalResidualKilograms);
    report.maximumRelativeMassError = fullIntervalRelativeError;
    report.absoluteTotalMassResidualKilograms = fullIntervalResidualKilograms;

    if (!allSubstagesConserved || !fullIntervalConserved) {
        // Reject violating step and retain the last valid committed volume state unchanged.
        report.stepAccepted = false;
        report.inventoryAfter = report.inventoryBefore;
        return report;
    }

    accumulateBoundaryFluxes(candidateVolume.cumulativeBoundaryFluxes, report.stepBoundaryFluxes);
    volume = std::move(candidateVolume);
    report.stepAccepted = true;
    return report;
}

} // namespace derivean::engine::stratifiedContinuum
