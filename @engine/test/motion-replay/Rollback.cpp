#include "Replay.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <cstdio>
#include <sstream>

namespace derivean::engine::test::motionReplay {
namespace {
auto beginTrial(seededPlanet::Store& store, const Snapshot& source, double maximumSeconds,
                execution::ExecutionLimits executionLimits = {}) {
    auto derivation = planetRun::planetDerivation(source);
    derivation.motionLimits.maximumSubstepSeconds = maximumSeconds;
    const auto limits = planetRun::planetRefinementLimits(source.initialPointCount);
    auto inputs = planetRun::planetRefinementInputs(derivation, limits.matter.maximumResultPoints);
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDeepTimeSample(base->time).value();
    const auto root = simulation::interval::rootInterval(base->matter->fields->revision);
    return refinement::beginRefinementSample<planetRun::PlanetGraph, planetRun::PlanetBindings>(
        store, base, prepared, root, std::move(inputs), limits, executionLimits, std::move(derivation));
}

void recordPublished(planetRestart::FieldEvidence& evidence, const auto& trial, const Snapshot& source) {
    const auto& published = trial.published;
    const auto& fields = published->matter->fields;
    const auto& endpoint = *trial.bindings.stage;
    const auto& report = trial.bindings.history.report;
    require(published == trial.store.read() && published->time == trial.targetTime &&
                fields->revision == source.sample->matter->fields->revision + 1 &&
                report.substeps == trial.counts.acceptedIntervals && report.elapsedSeconds == intervalSeconds,
            "a successful retry did not publish exactly one root interval");
    auto mechanics = endpoint.gravity.mechanics;
    mechanics.field = checked(simulation::gravity::assembleGravityField(fields));
    const Snapshot snapshot{source.runIdentity,
                            published,
                            endpoint.material.states,
                            std::move(mechanics),
                            trial.bindings.layerByPoint,
                            checked(world::measureSurfaceReference(published->matter)),
                            source.version,
                            source.initialPointCount,
                            std::make_shared<const simulation::motion::MotionReport>(report)};
    planetRestart::observePlanet(evidence, snapshot);
    observeReport(evidence, report);
    evidence.finish();
}
} // namespace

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
