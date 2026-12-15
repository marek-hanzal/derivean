#include "Replay.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/RepairOnce.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cstdio>
#include <limits>
#include <sstream>

namespace derivean::engine::test::motionReplay {
namespace {
auto beginTrial(seededPlanet::Store& store, const Snapshot& source, double maximumSeconds,
                execution::ExecutionLimits executionLimits = {},
                simulation::refinement::RefinementRequestLaw requests = {}) {
    auto derivation = planetRun::planetDerivation(source);
    derivation.motionLimits.maximumSubstepSeconds = maximumSeconds;
    const auto limits = planetRun::planetRefinementLimits(source.initialPointCount);
    auto inputs = planetRun::planetRefinementInputs(derivation, limits.matter.maximumResultPoints);
    if (requests) {
        inputs.requests = std::move(requests);
    }
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDeepTimeSample(base->time).value();
    const auto root = simulation::interval::rootInterval(base->matter->fields->revision);
    return refinement::beginRefinementSample<planetRun::PlanetGraph, planetRun::PlanetBindings>(
        store, base, prepared, root, std::move(inputs), limits, executionLimits, std::move(derivation));
}

Snapshot checkPublication(const auto& trial, const Snapshot& source) {
    const auto& published = trial.published;
    const auto& fields = published->matter->fields;
    const auto& endpoint = *trial.bindings.stage;
    const auto& report = trial.bindings.history.report;
    require(published == trial.store.read() && published->time == trial.targetTime &&
                fields->revision == source.sample->matter->fields->revision + 1 &&
                report.substeps == trial.counts.acceptedIntervals && report.elapsedSeconds == intervalSeconds,
            "the trial did not publish exactly one root interval");
    auto mechanics = endpoint.gravity.mechanics;
    mechanics.field = checked(simulation::gravity::assembleGravityField(fields));
    Snapshot snapshot{source.runIdentity,
                      published,
                      endpoint.material.states,
                      std::move(mechanics),
                      trial.bindings.layerByPoint,
                      checked(world::measureSurfaceReference(published->matter)),
                      source.version,
                      source.initialPointCount,
                      std::make_shared<const simulation::motion::MotionReport>(report)};
    planetInterval::recordCommittedInterval(source, snapshot, trial.counts, trial.bindings.remapAllowanceJoules,
                                            trial.bindings.motionStart());
    checkInterval(source, snapshot, trial.bindings.motionStart());
    return snapshot;
}

void recordPublished(planetRestart::FieldEvidence& evidence, const auto& trial, const Snapshot& source) {
    const auto snapshot = checkPublication(trial, source);
    planetRestart::observePlanet(evidence, snapshot);
    observeReport(evidence, *snapshot.motion);
    evidence.finish();
}

void checkMovingRepair(const Snapshot& source, WorkQueue& queue) {
    seededPlanet::Store store{*source.sample};
    const auto limit = planetRun::planetRefinementLimits(source.initialPointCount).matter.maximumResultPoints;
    auto trial = beginTrial(store, source, intervalSeconds, {}, repairOnce(source.sample->matter, limit));
    const auto outcome = execution::executeSample(trial, queue);
    require(outcome == execution::ExecutionStatus::committed && trial.published && trial.bindings.stage &&
                trial.counts.spatialRepairs == 1 && trial.counts.refinedParents >= 2,
            outcome ? "a moving control did not divide the shared edge" : outcome.error().reason);
    const auto& opening = *source.sample->matter->fields;
    const auto* start = trial.bindings.motionStart();
    const auto moving = [](const auto& fields) {
        return std::ranges::any_of(fields.momentumKilogramMetersPerSecond, [](auto value) {
            return value != world::Vector3Double{};
        });
    };
    require(start && start->extents.size() > opening.extents.size() && moving(opening) && moving(*start),
            "lost motion across a spatial repair");
    const auto after = checkPublication(trial, source);
    std::puts(std::format("S10 | moving repair at {} s | {} -> {} owners, {} substeps, S05 allowance {} J PASS",
                          source.sample->time.elapsedSeconds.str(), opening.extents.size(), after.material.size(),
                          after.motion->substeps, after.lastInterval->gravitationalRemapAllowanceJoules.value())
                  .c_str());
}
} // namespace

std::string interceptPressureCut(const Snapshot& source, std::uint64_t cutLimit, bool advanced) {
    seededPlanet::Store store{*source.sample};
    const auto base = store.read();
    WorkQueue queue{1};
    auto trial = beginTrial(store, source, std::numeric_limits<double>::infinity(), {.maximumSubdivisions = cutLimit});
    const auto outcome = execution::executeSample(trial, queue);
    require(!outcome, "compression beyond the S04 domain was published");
    const auto* limit = trial.bindings.unresolvedMaterialTrial();
    const auto message = std::format("opening {} Pa, accepted={}, cuts={}, {}", source.material.at(0).pressurePascals,
                                     trial.counts.acceptedIntervals, trial.counts.subdivisions, outcome.error().reason);
    const auto& occurrence = outcome.error().occurrence;
    const auto root = simulation::time::prepareDeepTimeSample(base->time).value().physical;
    const auto failed = simulation::time::physicalInterval(root, occurrence.interval);
    require(limit && limit->occurrence.interval == occurrence.interval && limit->occurrence.node == occurrence.node &&
                failed && failed->durationSeconds > 0 && failed->durationSeconds < root.durationSeconds &&
                (failed->beginSeconds > root.beginSeconds) == advanced &&
                failed->beginSeconds == root.beginSeconds + trial.bindings.history.coveredSeconds &&
                limit->reason.contains("point 0") && limit->reason.contains("No occupied solution") &&
                outcome.error().reason.contains("sample subdivision limit exhausted") &&
                (trial.counts.acceptedIntervals > 0) == advanced && trial.counts.subdivisions == cutLimit &&
                !trial.published && !trial.working && !trial.lease && store.read() == base,
            std::format("{}, S04 {}", message, limit ? limit->reason : "missing"));
    std::puts(std::format("S10 | S03 compression rollback at {} s, duration {} s | {} PASS", failed->beginSeconds.str(),
                          failed->durationSeconds.str(), message)
                  .c_str());
    return limit->reason;
}

void checkRollback(const Snapshot& fifth, const Snapshot& sixth) {
    std::stringstream previous{std::ios::in | std::ios::out | std::ios::binary};
    const auto observeOpening = [&](bool record) {
        planetRestart::FieldEvidence evidence{previous, "rollback opening", record};
        planetRestart::observePlanet(evidence, fifth);
        observeReport(evidence, *fifth.motion);
        evidence.finish();
    };
    observeOpening(true);

    const double maximumSeconds = std::min(intervalSeconds / 4., sixth.motion->longestSubstepSeconds / 2);
    WorkQueue queue{1};
    checkMovingRepair(fifth, queue);
    seededPlanet::Store clean{*fifth.sample};
    auto control = beginTrial(clean, fifth, maximumSeconds);
    const auto completed = execution::executeSample(control, queue);
    require(completed == execution::ExecutionStatus::committed && control.published && control.bindings.stage &&
                control.counts.subdivisions >= 3 && control.counts.acceptedIntervals >= 4 &&
                control.bindings.history.report.rejectedSubsteps > 0,
            completed ? "control did not exercise time subdivision" : completed.error().reason);
    std::stringstream expected{std::ios::in | std::ios::out | std::ios::binary};
    planetRestart::FieldEvidence recorded{expected, "clean subdivided interval", true};
    recordPublished(recorded, control, fifth);

    seededPlanet::Store store{*fifth.sample};
    const auto base = store.read();
    // Exhaust the S03 split budget on a later occurrence. A smaller MotionLimits budget
    // would reject the whole 10 s at admission before the first private substep.
    auto attempt = beginTrial(store, fifth, maximumSeconds, {.maximumSubdivisions = control.counts.subdivisions - 1});
    const auto outcome = execution::executeSample(attempt, queue);
    require(!outcome, "an underfunded motion step was published");
    const auto& failure = outcome.error();
    const auto& nodes = planetRun::PlanetGraph::plan.nodes;
    const auto root = simulation::time::prepareDeepTimeSample(base->time).value().physical;
    const auto rejected = simulation::time::physicalInterval(root, failure.occurrence.interval);
    require(failure.occurrence.node < nodes.size() && nodes[failure.occurrence.node].name == "advanceMotionInterval" &&
                failure.reason.contains("sample subdivision limit exhausted") && rejected &&
                rejected->beginSeconds > root.beginSeconds && rejected->durationSeconds > 0 &&
                rejected->beginSeconds == root.beginSeconds + attempt.bindings.history.coveredSeconds &&
                rejected->beginSeconds + rejected->durationSeconds <= root.beginSeconds + root.durationSeconds &&
                attempt.counts.acceptedIntervals > 0,
            "missing late motion failure location: " + failure.reason);
    require(!attempt.working && !attempt.lease && !attempt.published && store.read() == base,
            "a rejected substep leaked a publication, working state or lease");
    observeOpening(false);

    WorkQueue retryQueue{2};
    auto retry = beginTrial(store, fifth, maximumSeconds);
    const auto resumed = execution::executeSample(retry, retryQueue);
    require(resumed == execution::ExecutionStatus::committed && retry.published && retry.bindings.stage,
            resumed ? "retry did not publish" : resumed.error().reason);
    planetRestart::FieldEvidence compared{expected, "retry after rollback", false};
    recordPublished(compared, retry, fifth);
    const auto ordinary =
        checked(PlanetModel::advance(fifth, simulation::time::prepareDeepTimeSample(base->time).value(), queue));
    checkInterval(fifth, *ordinary);
    compareBoundary(sixth, *ordinary, "default continuation after rollback");
    std::puts(std::format("S10 | rejected at {} s after {} private substeps | {} | retry {} substeps PASS",
                          rejected->beginSeconds.str(), attempt.counts.acceptedIntervals, failure.reason,
                          retry.counts.acceptedIntervals)
                  .c_str());
}
} // namespace derivean::engine::test::motionReplay
