#include "CheckExecution.hpp"
#include "ExecutionControl.hpp"
#include "calculation-execution/fn/ExecuteSequence.hpp"
#include <cstdio>

namespace derivean::engine::test {
bool checkWakeIteration();
bool checkBoundary();

namespace {
using namespace control;
using execution::executeSample;
using execution::ExecutionStatus;

void require(bool valid, const char* message) {
    if (!valid) {
        throw std::runtime_error(message);
    }
}

void checkRetry(WorkQueue& workers) {
    Store store(initialSample());
    const auto base = store.read();
    Trace rejected;
    auto first = controlAttempt(store, base, rejected, true);
    auto failure = executeSample(first, workers);
    require(!failure && failure.error().reason == "energy imbalance" && failure.error().occurrence.area == 1 &&
                first.counts.acceptedIntervals == 2 && store.read() == base,
            "second half rejected after an accepted half and separate area");
    require(!executeSample(first, workers), "a failed attempt cannot be resumed");
    auto projection = controlAttempt(store, base, rejected);
    projection.bindings.rejectProjection = true;
    const auto discarded = executeSample(projection, workers);
    require(!discarded && discarded.error().reason == "cannot project second half" &&
                projection.counts.acceptedIntervals == 2 && !projection.working && store.read() == base,
            "failed projection retained a partially updated candidate");
    Trace trace;
    auto attempt = controlAttempt(store, base, trace);
    require(executeSample(attempt, workers, 0) == ExecutionStatus::paused && attempt.counts.evaluations == 0,
            "zero work");
    for (std::size_t count = 1; count <= 6; ++count) {
        const auto result = executeSample(attempt, workers, 1);
        require(attempt.counts.evaluations == count, "a one-node budget must do exactly one calculation");
        if (count < 6) {
            require(result == ExecutionStatus::paused && store.read() == base,
                    "trial or partial revision became visible");
        } else {
            require(result == ExecutionStatus::committed, "last evaluation did not publish");
        }
    }
    const auto final = store.read();
    const auto& fields = *final->matter->fields;
    // All values are small binary integers. The two successful 2 J increments replace 9 J trials.
    require(trace.independentCalls == 1 && trace.trials == std::vector<double>{9, 9, 2, 9, 2} &&
                attempt.counts.repetitions == 2 && attempt.counts.subdivisions == 1,
            "unexpected pass count or provisional output");
    require(fields.internalEnergyJoules[0] == 96 && fields.internalEnergyJoules[1] == 104 &&
                fields.internalEnergyJoules[2] == 97 && fields.internalEnergyJoules[3] == 103 &&
                final->continuation == Memory{4, 3} && fields.revision == base->matter->fields->revision + 1 &&
                final->time.elapsedSeconds == base->time.elapsedSeconds + 2,
            "trial leaked or independent update lost");
    Trace clean;
    Store reference(*base);
    auto direct = controlAttempt(reference, reference.read(), clean);
    WorkQueue serial;
    require(executeSample(direct, serial) == ExecutionStatus::committed &&
                fields.internalEnergyJoules == reference.read()->matter->fields->internalEnergyJoules &&
                final->continuation == reference.read()->continuation && final->time == reference.read()->time,
            "retry differs from clean one-worker result");
}

void checkAttempts(WorkQueue& workers) {
    Store store(initialSample());
    const auto previous = store.read();
    store.replace(*previous);
    const auto current = store.read();
    Trace trace;
    auto stale = controlAttempt(store, previous, trace);
    require(!executeSample(stale, workers) && stale.counts.evaluations == 0 && store.read() == current,
            "stale base with identical fields and time accepted");
    auto paused = controlAttempt(store, current, trace);
    require(executeSample(paused, workers, 1) == ExecutionStatus::paused, "pause before validating another request");
    auto wrong = chronology::prepareDayTimeSample(current->time, 1).value();
    wrong.after.elapsedSeconds += 1;
    auto invalid = execution::beginSample<Control>(store, current, wrong, ControlBindings{wrong.physical, trace},
                                                   {{1, "paired", 1, interval::rootInterval(1)}});
    auto badLimits = controlAttempt(store, current, trace, false, nullptr, {0, 1});
    require(!executeSample(invalid, workers) && !executeSample(badLimits, workers) &&
                executeSample(paused, workers) == ExecutionStatus::committed,
            "invalid request revoked valid paused sample");
    const auto next = store.read();
    auto superseded = controlAttempt(store, next, trace);
    auto latest = controlAttempt(store, next, trace, false, nullptr, {1, 1});
    require(!executeSample(superseded, workers) && superseded.counts.evaluations == 0, "superseded attempt did work");
    const auto limit = executeSample(latest, workers);
    require(!limit && limit.error().occurrence.iteration == 1 && limit.error().reason.contains("feedback limit") &&
                store.read() == next,
            "a balance alone cannot accept an unconverged iteration");
}

void checkDiagnostics(WorkQueue& workers) {
    // The first plan node shares the same frame but only the second requests a cut.
    using Shared = Graph<Source<Context>, Source<Initial>, Node<"first", "outside", independent>,
                         Node<"request", "paired", propose>, Iteration<Previous, Initial, Next>>;
    auto initial = initialSample();
    initial.continuation.pendingJoules = 6;
    Store store(initial);
    const auto base = store.read();
    const auto root = interval::rootInterval(1);
    Trace trace;
    const auto longSample = chronology::prepareDayTimeSample(base->time, 2).value();
    auto limited = execution::beginSample<Shared>(store, base, longSample, ControlBindings{longSample.physical, trace},
                                                  {{1, "paired", 1, root}, {1, "outside", 2, root}}, {2, 0});
    const auto split = executeSample(limited, workers);
    const bool located = !split && split.error().occurrence.node == 1 && split.error().occurrence.area == 1 &&
                         split.error().occurrence.interval == root &&
                         split.error().reason.contains("subdivision limit") && store.read() == base;
    const auto shortSample = chronology::prepareDayTimeSample(base->time, 1).value();
    auto broken =
        execution::beginSample<Control>(store, base, shortSample, ControlBindings{shortSample.physical, trace, true},
                                        {{1, "paired", 1, root}, {2, "outside", 2, root}});
    const auto imbalance = executeSample(broken, workers);
    const bool joint = !imbalance && imbalance.error().occurrence.node == noIndex &&
                       imbalance.error().reason.contains("area 1 node propose") &&
                       imbalance.error().reason.contains("area 2 node separate") &&
                       imbalance.error().reason.contains("energy imbalance") && store.read() == base;
    if (!located || !joint) {
        std::fprintf(stderr, "Expected cut at node 1 area 1 and joint balance failure, got node %u area %llu and %s\n",
                     split ? noIndex : split.error().occurrence.node,
                     split ? 0ULL : static_cast<unsigned long long>(split.error().occurrence.area),
                     imbalance ? "commit" : imbalance.error().reason.c_str());
        throw std::runtime_error("incorrect execution diagnostics");
    }
}

void checkSequence(WorkQueue& workers) {
    auto initial = initialSample();
    initial.time = chronology::deepTimeBoundary(0, 7).value();
    initial.continuation.pendingJoules = 20;
    Store store(initial);
    Trace trace;
    const auto request = [&](int steps, bool rejectThird) {
        const auto first = store.read();
        const auto target = chronology::deepTimeTarget(first->time, steps).value();
        return execution::beginSequence(first, target - first->time.step, [&, rejectThird](const Store::View& view) {
            const auto next = chronology::prepareDeepTimeSample(view->time).value();
            return execution::beginSample<Control>(
                store, view, next, ControlBindings{next.physical, trace, rejectThird && next.after.step == 3},
                {{1, "paired", 1, interval::rootInterval(next.after.step)}});
        });
    };
    auto interrupted = request(2, false);
    const auto unchanged = store.read();
    require(execution::executeSequence(interrupted, workers, 0) == ExecutionStatus::paused && !interrupted.active &&
                interrupted.remaining == 2 && store.read() == unchanged,
            "zero sequence budget");
    require(execution::executeSequence(interrupted, workers, 2) == ExecutionStatus::paused && !interrupted.active &&
                interrupted.remaining == 1 && interrupted.current == store.read(),
            "a sequence paused exactly at the publication boundary ran ahead");
    store.replace(*interrupted.current);
    const auto restored = store.read();
    const auto trials = trace.trials.size();
    require(!execution::executeSequence(interrupted, workers) && trace.trials.size() == trials &&
                store.read() == restored && !execution::executeSequence(interrupted, workers),
            "old sequence followed replacement session through a matching revision number");
    auto retry = request(1, false);
    require(execution::executeSequence(retry, workers) == ExecutionStatus::committed && store.read()->time.step == 2,
            "fresh request after session replacement");
    store.replace(initial);
    auto failed = request(5, true);
    const auto result = execution::executeSequence(failed, workers);
    require(!result && result.error().reason == "energy imbalance" && failed.remaining == 3 &&
                failed.current == store.read() && store.read()->time.step == 2 &&
                store.read()->continuation.pendingJoules == 16,
            "requested five steps, failed on third, expected two committed and 16 J pending");
    auto resume = request(3, false);
    require(execution::executeSequence(resume, workers, 3) == ExecutionStatus::paused && store.read()->time.step == 3 &&
                resume.remaining == 2 && resume.active.has_value(),
            "a work pause lost the pending fourth step");
    require(execution::executeSequence(resume, workers) == ExecutionStatus::committed && store.read()->time.step == 5 &&
                store.read()->continuation.pendingJoules == 10,
            "resume to fifth boundary");
    const auto fifth = store.read();
    store.replace(initial);
    auto straight = request(5, false);
    require(execution::executeSequence(straight, workers) == ExecutionStatus::committed &&
                store.read()->time == fifth->time && store.read()->continuation == fifth->continuation &&
                store.read()->matter->fields->internalEnergyJoules == fifth->matter->fields->internalEnergyJoules,
            "direct +5 differs from rejection and retry");
    auto capped = request(5, false);
    require(execution::executeSequence(capped, workers) == ExecutionStatus::committed && store.read()->time.step == 7 &&
                store.read()->matter->fields->revision == 8 && store.read()->continuation.pendingJoules == 6,
            "Deep Time target cap or persistent continuation");
}

void checkLateResult(WorkQueue& workers) {
    Store store(initialSample());
    const auto base = store.read();
    Trace trace;
    Gate gate;
    auto delayed = controlAttempt(store, base, trace, false, &gate);
    std::expected<ExecutionStatus, execution::ExecutionFailure> result;
    std::jthread runner([&] {
        result = executeSample(delayed, workers);
    });
    gate.started.wait();
    store.replace(*base);
    const auto replacement = store.read();
    gate.resume.count_down();
    runner.join();
    require(!result && result.error().reason.contains("superseded") && delayed.counts.batches == 1 &&
                trace.trials.empty() && store.read() == replacement,
            "late result escaped after session replacement");
    auto retry = controlAttempt(store, replacement, trace);
    require(executeSample(retry, workers) == ExecutionStatus::committed, "queue not reusable after late work");
}
} // namespace

bool checkExecution() try {
    WorkQueue workers(3);
    checkRetry(workers);
    checkAttempts(workers);
    checkDiagnostics(workers);
    checkSequence(workers);
    checkLateResult(workers);
    require(checkWakeIteration(), "late activation");
    require(checkBoundary(), "shared transfer boundary");
    std::puts("Execution | rollback, bounded work, repeat, concurrent replacement and retry PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Execution failure: %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
