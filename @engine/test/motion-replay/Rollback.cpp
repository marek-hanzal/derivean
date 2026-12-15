#include "ReplayTrial.hpp"
#include "planet-run/RepairOnce.hpp"
#include <cstdio>
#include <limits>
#include <sstream>

namespace derivean::engine::test::motionReplay {
namespace {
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
    const auto message =
        std::format("opening {} Pa, accepted={}, subdivisions={}, {}", source.material.at(0).pressurePascals,
                    trial.counts.acceptedIntervals, trial.counts.subdivisions, outcome.error().reason);
    const auto& occurrence = outcome.error().occurrence;
    const auto root = simulation::time::prepareDeepTimeSample(base->time).value().physical;
    const auto failed = simulation::time::physicalInterval(root, occurrence.interval);
    // Five halvings admit 1/32 s. Three more halve the entire remaining 31/32 s before rejection.
    const ExactSeconds covered = advanced ? root.durationSeconds / 32 : ExactSeconds{0};
    const ExactSeconds duration = (root.durationSeconds - covered) / (advanced ? 8 : 2);
    require(limit && limit->occurrence.interval == occurrence.interval && limit->occurrence.node == occurrence.node &&
                failed && root.durationSeconds == 1 && failed->durationSeconds == duration &&
                failed->beginSeconds == root.beginSeconds + covered &&
                trial.bindings.history.coveredSeconds == covered && limit->reason.contains("point 0") &&
                limit->reason.contains("No occupied solution") &&
                outcome.error().reason.contains("sample subdivision limit exhausted") &&
                trial.counts.acceptedIntervals == (advanced ? 1U : 0U) && trial.counts.subdivisions == cutLimit &&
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

    // Only the test requests a shorter attempt. The physical root still spans one of N equal parts.
    constexpr double maximumSeconds = intervalSeconds / 4.;
    WorkQueue queue{1};
    checkMovingRepair(fifth, queue);
    seededPlanet::Store clean{*fifth.sample};
    auto control = beginTrial(clean, fifth, maximumSeconds);
    const auto completed = execution::executeSample(control, queue);
    require(completed == execution::ExecutionStatus::committed && control.published && control.bindings.stage &&
                control.counts.subdivisions == 3 && control.counts.acceptedIntervals == 4 &&
                control.bindings.history.report.rejectedSubsteps == 3,
            completed ? "control did not exercise time subdivision" : completed.error().reason);
    const auto cleanEndpoint = checkPublication(control, fifth);
    compareDirect(fifth, cleanEndpoint, maximumSeconds);

    // Non-dividing cap. Three accepted prefixes leave a shorter final sibling.
    constexpr double prefixSeconds = intervalSeconds * 3. / 10;
    seededPlanet::Store unequal{*fifth.sample};
    auto prefixes = beginTrial(unequal, fifth, prefixSeconds);
    for (std::uint64_t cut = 1; cut <= 3; ++cut) {
        pauseUntil(prefixes, queue, [&] {
            return prefixes.counts.subdivisions == cut;
        });
        const auto& group = prefixes.groups.at(0);
        const auto& left = group.roots.at(0).interval;
        const auto& right = group.pending.back().at(0).interval;
        const auto end = simulation::interval::positionIdentity({left, {1, 1}}).value();
        const auto start = simulation::interval::positionIdentity({right, {0, 1}}).value();
        require(end == start && end.coordinate == simulation::interval::LocalCoordinate{3 * cut, 10} &&
                    prefixes.counts.acceptedIntervals == cut - 1 &&
                    prefixes.bindings.history.coveredSeconds == ExactSeconds{3 * (cut - 1), 10} * intervalSeconds &&
                    unequal.read()->matter == fifth.sample->matter,
                std::format("expected a private split at {}/10 of root {}", 3 * cut, fifth.sample->time.step));
    }
    const auto finished = execution::executeSample(prefixes, queue);
    require(finished == execution::ExecutionStatus::committed && prefixes.published && prefixes.bindings.stage,
            finished ? "incomplete unequal split" : finished.error().reason);
    const auto endpoint = checkPublication(prefixes, fifth);
    compare(endpoint.motion->shortestSubstepSeconds, intervalSeconds - 3 * prefixSeconds, "trailing interval s");
    compare(endpoint.motion->longestSubstepSeconds, prefixSeconds, "leading interval s");
    compareDirect(fifth, endpoint, prefixSeconds);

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
    const auto first = simulation::interval::positionIdentity({failure.occurrence.interval, {0, 1}});
    const auto last = simulation::interval::positionIdentity({failure.occurrence.interval, {1, 1}});
    const auto duration = ExactSeconds{totalSeconds, configuration.stepCount};
    require(
        first && last && first->coordinate == simulation::interval::LocalCoordinate{1, 2} &&
            last->coordinate == simulation::interval::LocalCoordinate{1, 1} && failure.occurrence.node < nodes.size() &&
            nodes[failure.occurrence.node].name == "advanceMotionInterval" &&
            failure.reason.contains("sample subdivision limit exhausted") && rejected &&
            root.durationSeconds == duration && rejected->beginSeconds == duration * (2 * base->time.step + 1) / 2 &&
            rejected->durationSeconds == duration / 2 &&
            rejected->beginSeconds == root.beginSeconds + attempt.bindings.history.coveredSeconds &&
            rejected->beginSeconds + rejected->durationSeconds == root.beginSeconds + root.durationSeconds &&
            attempt.counts.acceptedIntervals == 2 && attempt.counts.subdivisions == 2,
        "missing late motion failure location: " + failure.reason);
    require(!attempt.working && !attempt.lease && !attempt.published && store.read() == base,
            "a rejected substep leaked a publication, working state or lease");
    observeOpening(false);

    WorkQueue retryQueue{2};
    auto retry = beginTrial(store, fifth, maximumSeconds);
    const auto resumed = execution::executeSample(retry, retryQueue);
    require(resumed == execution::ExecutionStatus::committed && retry.published && retry.bindings.stage,
            resumed ? "retry did not publish" : resumed.error().reason);
    compareBoundary(cleanEndpoint, checkPublication(retry, fifth), "retry after rollback");
    const auto ordinary =
        checked(PlanetModel::advance(fifth, simulation::time::prepareDeepTimeSample(base->time).value(), queue));
    checkInterval(fifth, *ordinary);
    compareBoundary(sixth, *ordinary, "default continuation after rollback");
    compareDirect(fifth, *ordinary, std::numeric_limits<double>::infinity());
    std::puts(std::format("S10 | rejected at {} s after {} private substeps | {} | retry {} substeps PASS",
                          rejected->beginSeconds.str(), attempt.counts.acceptedIntervals, failure.reason,
                          retry.counts.acceptedIntervals)
                  .c_str());
}
} // namespace derivean::engine::test::motionReplay
