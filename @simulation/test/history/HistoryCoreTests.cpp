#include "SimulationTestSupport.hpp"
#include "history/HistoryArenaAndLedgerTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

namespace derivean::simulation::test {
namespace {

void checkColumnPlanetHistoryCommitAndRollback(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L=2 column planet initializes for history check");
    if (!initialized) {
        return;
    }

    const time::PhysicalInterval oneMillionYears{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    history::CausalHistoryLedger ledger;
    planetEvolution::PlanetStepInputs inputs{};
    inputs.historyLedger = &ledger;
    inputs.historyRunIdentifier = 7U;
    inputs.historyPublishSequence = 1U;

    const auto rejectedWithoutCandidate = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    requireSimulationCondition(failures, !rejectedWithoutCandidate.has_value() && ledger.publishedEventCount() == 0U,
                               "advancePlanetColumns rejects a closed history ledger without ghost events");

    ledger.beginCandidate();
    const auto committed = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    const std::size_t expectedEvents =
        1U + (committed && committed->fracture.newlyFracturedEdgeCount > 0U ? 1U : 0U) +
        (committed && committed->tectonics.subductedBasaltRecycledKilograms > 0.0 ? 1U : 0U) +
        (committed && committed->impacts.incomingBolideCount > 0U ? 1U : 0U) +
        (committed && committed->impacts.solidCrustImpactCount > 0U ? 1U : 0U);
    requireSimulationCondition(
        failures, committed.has_value() && ledger.totalEventCount() == expectedEvents,
        "advancePlanetColumns stages IntervalCommit (and FissureFormation if fractured) in active candidate");
    ledger.rollbackCandidate();
    requireSimulationCondition(failures, ledger.totalEventCount() == 0U && ledger.publishedEventCount() == 0U,
                               "Rolling back a staged planet step leaves zero ghost history events");

    ledger.beginCandidate();
    const auto secondCommitted = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    ledger.commitCandidate();
    requireSimulationCondition(failures, secondCommitted.has_value() && ledger.publishedEventCount() == expectedEvents,
                               "Committing a staged planet step publishes exact IntervalCommit and fracture events");
}

} // namespace

int runHistoryCoreTests() {
    int failures = 0;
    checkPagedAndScratchArenas(failures);
    checkPagedHistoryChannelAndCausalLedger(failures);
    checkColumnPlanetHistoryCommitAndRollback(failures);
    return failures;
}

} // namespace derivean::simulation::test
