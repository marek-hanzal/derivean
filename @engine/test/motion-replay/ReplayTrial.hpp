#pragma once
#include "Replay.hpp"
#include "gravity/fn/Gravity.hpp"
#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"

namespace derivean::engine::test::motionReplay {
inline auto beginTrial(seededPlanet::Store& store, const Snapshot& source, double maximumSeconds,
                       execution::ExecutionLimits executionLimits = {},
                       simulation::refinement::RefinementRequestLaw requests = {},
                       std::optional<ExactSeconds> daySeconds = {}) {
    auto derivation = planetRun::planetDerivation(source);
    derivation.motionLimits.maximumSubstepSeconds = maximumSeconds;
    const auto limits = planetRun::planetRefinementLimits(source.initialPointCount);
    auto inputs = planetRun::planetRefinementInputs(derivation, limits.matter.maximumResultPoints);
    if (requests) {
        inputs.requests = std::move(requests);
    }
    const auto base = store.read();
    const auto prepared = daySeconds ? simulation::time::prepareDayTimeSample(base->time, *daySeconds).value()
                                     : simulation::time::prepareDeepTimeSample(base->time).value();
    const auto root = simulation::interval::rootInterval(base->matter->fields->revision);
    return refinement::beginRefinementSample<planetRun::PlanetGraph, planetRun::PlanetBindings>(
        store, base, prepared, root, std::move(inputs), limits, executionLimits, std::move(derivation));
}

inline void pauseUntil(auto& attempt, WorkQueue& workers, auto ready) {
    while (!ready()) {
        const auto result = execution::executeSample(attempt, workers, 1);
        require(result == execution::ExecutionStatus::paused,
                result ? "expected a private S03 boundary" : result.error().reason);
    }
}

inline Snapshot checkPublication(const auto& trial, const Snapshot& source) {
    require(trial.published && trial.bindings.stage, "missing publication or final motion stage");
    const auto& published = trial.published;
    const auto& fields = published->matter->fields;
    const auto& endpoint = *trial.bindings.stage;
    const auto& report = trial.bindings.history.report;
    require(published == trial.store.read() && published->time == trial.targetTime &&
                fields->revision == source.sample->matter->fields->revision + 1 &&
                report.substeps == trial.counts.acceptedIntervals &&
                trial.bindings.history.coveredSeconds ==
                    published->time.elapsedSeconds - source.sample->time.elapsedSeconds &&
                report.rejectedSubsteps == trial.counts.subdivisions,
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
} // namespace derivean::engine::test::motionReplay
