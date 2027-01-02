#pragma once

#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "planet-evolution/fn/RecordPlanetStepSummaries.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "planet-evolution/schema/PlanetStepResult.hpp"
#include "planet-evolution/schema/PlanetStepScratchWorkspace.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>
#include <expected>
#include <limits>
#include <span>
#include <string>
#include <utility>

namespace derivean::simulation::planetEvolution::detail {

[[nodiscard]] inline std::expected<planetColumns::PlanetColumnBalance, std::string> validateCommittedPlanetStepStart(
    const planetColumns::PlanetColumns& committedColumns, const time::PhysicalInterval& interval,
    const PlanetStepInputs& inputs) {
    if (interval.durationSeconds <= time::ExactSeconds{0}) {
        return std::unexpected("Planet step requires a positive physical duration");
    }
    if (committedColumns.revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet revision exhausted");
    }
    if (inputs.historyLedger && !inputs.historyLedger->hasActiveCandidate()) {
        return std::unexpected("Planet step requires an open history candidate");
    }
    if (inputs.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (inputs.precomputedCommittedBalance != nullptr) {
        if (!committedColumns.grid || committedColumns.columnCount() == 0U) {
            return std::unexpected("PlanetColumns requires a non-empty neutral VoronoiSphereGrid");
        }
        return *inputs.precomputedCommittedBalance;
    }
    return planetColumns::validateAndComputePlanetColumnBalance(committedColumns, inputs.workQueue);
}

[[nodiscard]] inline std::expected<void, std::string> completeSubstepFinalFlexureAndHydrosphere(
    const time::PhysicalInterval& substepInterval, const time::ExactSeconds& firstFlexureHalfDuration,
    double substepDurationSeconds, const QuasiStaticBedrockSnapshot* activeQuasiStaticBedrock,
    double activeBedrockRetentionFactor, const PlanetStepInputs& inputs, PlanetStepScratchWorkspace& scratch,
    PlanetStepResult& result) {
    const time::PhysicalInterval finalFlexureInterval =
        activeQuasiStaticBedrock != nullptr
            ? substepInterval
            : time::PhysicalInterval{
                  .beginSeconds = substepInterval.beginSeconds + firstFlexureHalfDuration,
                  .durationSeconds = substepInterval.durationSeconds - firstFlexureHalfDuration,
              };
    if (activeQuasiStaticBedrock != nullptr) {
        refreshQuasiStaticBedrockElevation(result.columns, *activeQuasiStaticBedrock, activeBedrockRetentionFactor,
                                           inputs.workQueue);
    } else {
        planetColumns::refreshColumnIsostasyPreservingFlexure(result.columns, inputs.workQueue);
    }
    const std::span<const double> priorFlexureForSolve =
        activeQuasiStaticBedrock != nullptr ? std::span<const double>(scratch.bedrockSnapshot.flexuralDeflectionMeters)
                                            : std::span<const double>{};
    auto flexure = columnFlexure::evolveColumnFlexure(result.columns, finalFlexureInterval, inputs.cancellation,
                                                      inputs.workQueue, priorFlexureForSolve);
    if (!flexure) {
        return std::unexpected("Column flexure: " + flexure.error());
    }
    accumulateFlexureSummary(result.flexure, *flexure);

    // Drain any incremental condensate from the second thermal half and re-level basins hydrostatically over the newly
    // flexed trenches/forebulges with applyCoupledWaterLoadIsostasy = false (submarine flexure already incorporates
    // true (rho_m - rho_w) * g water-infill coupling without local 1.435x Airy amplification).
    auto postFlexureHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
        result.columns, substepInterval, inputs.cancellation, inputs.workQueue, false, nullptr,
        &scratch.surfaceEvolutionOutput.substepOceanBasalHeatFlux, &scratch.stepClimateCache,
        0.5 * substepDurationSeconds, false);
    if (!postFlexureHydrosphere) {
        return std::unexpected("Column hydrosphere (post-flexure): " + postFlexureHydrosphere.error());
    }
    accumulateHydrosphereSummary(result.hydrosphere, *postFlexureHydrosphere);
    return {};
}

} // namespace derivean::simulation::planetEvolution::detail
