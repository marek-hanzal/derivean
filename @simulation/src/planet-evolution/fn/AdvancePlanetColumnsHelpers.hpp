#pragma once

#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"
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

// Verifies full-interval conservation closure directly between two already-validated PlanetColumnBalance snapshots
// when executedSubstepCount > 1U so multi-substep runs never re-scan all columns and stratigraphy layers a second time.
[[nodiscard]] inline std::expected<void, std::string> verifyFullIntervalBalanceFromSubstepEnd(
    const planetColumns::PlanetColumnBalance& beforeBalance, const planetColumns::PlanetColumnBalance& afterBalance,
    const planetColumns::PlanetColumns& afterColumns, double intervalDurationSeconds) {
    const double planetRadiusMeters = std::max(afterColumns.parameters.referenceRadiusMeters, 1.0);
    auto bolideDeltas =
        planetColumns::detail::verifyBolideMassAndMomentumStep(beforeBalance, afterBalance, planetRadiusMeters);
    if (!bolideDeltas) {
        return std::unexpected(std::move(bolideDeltas.error()));
    }
    auto stepEscapedGas = planetColumns::detail::verifyConstituentMassStep(beforeBalance, afterBalance, *bolideDeltas);
    if (!stepEscapedGas) {
        return std::unexpected(std::move(stepEscapedGas.error()));
    }
    const auto deltaScalar = [](double beforeValue, double beforeComp, double afterValue, double afterComp) noexcept {
        return planetColumns::computeCompensatedScalarDelta(beforeValue, beforeComp, afterValue, afterComp);
    };
    const auto& beforeBolide = beforeBalance.bolideLedger;
    const auto& afterBolide = afterBalance.bolideLedger;
    const double radiogenic = deltaScalar(
        beforeBalance.cumulativeRadiogenicHeatJoules, beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
        afterBalance.cumulativeRadiogenicHeatJoules, afterBalance.cumulativeRadiogenicHeatCompensationJoules);
    const double solar = deltaScalar(
        beforeBalance.cumulativeSolarInputEnergyJoules, beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
        afterBalance.cumulativeSolarInputEnergyJoules, afterBalance.cumulativeSolarInputEnergyCompensationJoules);
    const double incomingEnthalpy =
        deltaScalar(beforeBolide.incomingEnthalpyJoules, beforeBolide.incomingEnthalpyCompensationJoules,
                    afterBolide.incomingEnthalpyJoules, afterBolide.incomingEnthalpyCompensationJoules);
    const double atmHeat = deltaScalar(
        beforeBolide.atmosphericHeatingEnergyJoules, beforeBolide.atmosphericHeatingEnergyCompensationJoules,
        afterBolide.atmosphericHeatingEnergyJoules, afterBolide.atmosphericHeatingEnergyCompensationJoules);
    const double shockHeat =
        deltaScalar(beforeBolide.shockThermalEnergyJoules, beforeBolide.shockThermalEnergyCompensationJoules,
                    afterBolide.shockThermalEnergyJoules, afterBolide.shockThermalEnergyCompensationJoules);
    const double seismic = deltaScalar(beforeBolide.seismicEnergyJoules, beforeBolide.seismicEnergyCompensationJoules,
                                       afterBolide.seismicEnergyJoules, afterBolide.seismicEnergyCompensationJoules);
    const double ejectaWork =
        deltaScalar(beforeBolide.ejectaWorkEnergyJoules, beforeBolide.ejectaWorkEnergyCompensationJoules,
                    afterBolide.ejectaWorkEnergyJoules, afterBolide.ejectaWorkEnergyCompensationJoules);
    const double radiated = deltaScalar(
        beforeBalance.cumulativeRadiatedEnergyJoules, beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
        afterBalance.cumulativeRadiatedEnergyJoules, afterBalance.cumulativeRadiatedEnergyCompensationJoules);
    const double escapedAtmEnergy =
        afterBalance.cumulativeEscapedAtmosphericEnergyJoules - beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
    const double coreDelta =
        deltaScalar(beforeBalance.coreInternalEnergyJoules, beforeBalance.coreInternalEnergyCompensationJoules,
                    afterBalance.coreInternalEnergyJoules, afterBalance.coreInternalEnergyCompensationJoules);
    const double mantleDelta =
        deltaScalar(beforeBalance.mantleInternalEnergyJoules, beforeBalance.mantleInternalEnergyCompensationJoules,
                    afterBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyCompensationJoules);
    const double crustDelta =
        deltaScalar(beforeBalance.crustInternalEnergyJoules, beforeBalance.crustInternalEnergyCompensationJoules,
                    afterBalance.crustInternalEnergyJoules, afterBalance.crustInternalEnergyCompensationJoules);
    const double volatileDelta = afterBalance.volatileAndAtmosphereInternalEnergyJoules -
                                 beforeBalance.volatileAndAtmosphereInternalEnergyJoules;

    world::CompensatedSum actualSum{};
    world::accumulate(actualSum, coreDelta);
    world::accumulate(actualSum, mantleDelta);
    world::accumulate(actualSum, crustDelta);
    world::accumulate(actualSum, volatileDelta);
    world::CompensatedSum expectedSum{};
    world::accumulate(expectedSum, radiogenic);
    world::accumulate(expectedSum, solar);
    world::accumulate(expectedSum, incomingEnthalpy);
    world::accumulate(expectedSum, atmHeat);
    world::accumulate(expectedSum, shockHeat);
    world::accumulate(expectedSum, seismic);
    world::accumulate(expectedSum, ejectaWork);
    world::accumulate(expectedSum, -radiated);
    world::accumulate(expectedSum, -escapedAtmEnergy);
    const double residual = std::abs(world::combined(actualSum) - world::combined(expectedSum));
    const double mantleScale = std::max(
        {std::abs(beforeBalance.mantleInternalEnergyJoules), std::abs(afterBalance.mantleInternalEnergyJoules), 1.0});
    const double crustVolatileScale = std::max({std::abs(beforeBalance.crustInternalEnergyJoules),
                                                std::abs(afterBalance.crustInternalEnergyJoules), 1.0}) +
                                      std::max({std::abs(beforeBalance.volatileAndAtmosphereInternalEnergyJoules),
                                                std::abs(afterBalance.volatileAndAtmosphereInternalEnergyJoules), 1.0});
    const double exchangeScale = std::abs(radiogenic) + std::abs(solar) + std::abs(incomingEnthalpy) +
                                 std::abs(atmHeat) + std::abs(shockHeat) + std::abs(seismic) + std::abs(ejectaWork) +
                                 std::abs(radiated) + std::abs(escapedAtmEnergy);
    const double basalPower =
        std::max(beforeBalance.totalAbsoluteBasalHeatPowerWatts, afterBalance.totalAbsoluteBasalHeatPowerWatts);
    const double basalExchange = (intervalDurationSeconds > 0.0) ? (basalPower * intervalDurationSeconds) : 0.0;
    const double internalTransfer =
        (crustDelta * mantleDelta < 0.0) ? std::min(std::abs(crustDelta), std::abs(mantleDelta)) : 0.0;
    const double mantleDriver = std::max(radiogenic + std::max(0.0, -coreDelta) + shockHeat + incomingEnthalpy,
                                         1.25 * basalExchange + std::max(0.0, coreDelta));
    const double mantleTolerance =
        std::max(std::min(1.0e-13 * mantleScale, mantleDriver), std::min(1.0e-15 * mantleScale, internalTransfer));
    const double energyTolerance =
        std::max(1.0e12, mantleTolerance + 1.0e-15 * crustVolatileScale + 2.0e-13 * exchangeScale);
    if (residual > energyTolerance) {
        return std::unexpected("Full-interval energy conservation violated across multi-substep advance");
    }
    return {};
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
