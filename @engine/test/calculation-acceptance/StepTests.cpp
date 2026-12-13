#include "Expect.hpp"
#include "StepGraph.hpp"
#include "calculation-execution/fn/ExecuteSequence.hpp"

namespace derivean::engine::test {
namespace {
using namespace steps;
namespace time = simulation::time;
using execution::executeSample;
using execution::ExecutionStatus;
constexpr std::uint64_t totalSeconds = 144'155'116'800'000'000;

void compareSample(const EventStore::View& actual, const EventStore::View& reference) {
    compareMatter(*actual->matter->fields, *reference->matter->fields);
    require(actual->continuation == reference->continuation && actual->time == reference->time,
            "jump changed continuation or time");
}

auto jumps(WorkQueue& queue, std::initializer_list<int> requests, bool interrupt = false) {
    EventStore store{startEvent(time::deepTimeBoundary(0, 7).value())};
    const auto initial = store.read();
    require(!time::deepTimeTarget(initial->time, -1) && store.read() == initial, "invalid jump advanced the world");
    std::vector<EventStore::View> history;
    const auto record = [&](const EventStore::View& current) {
        require(current == store.read(), "sequence advanced from a different published handle");
        if (current == initial || (!history.empty() && current == history.back())) {
            return;
        }
        const auto index = history.size() + 1;
        require(current->time.step == index && current->time.elapsedSeconds * 7 == totalSeconds * index &&
                    current->matter->fields->revision == index + 1,
                "unexpected accepted Deep Time boundary");
        const auto energies = eventEnergies(current->matter);
        compare(energies[0], 1000 - 10 * index, "A after jump J");
        compare(energies[1], 100 + 10 * index, "B after jump J");
        compare(current->continuation.receivedJoules, 10 * index, "received after jump J");
        history.push_back(current);
    };
    for (const int request : requests) {
        const auto base = store.read();
        const auto target = time::deepTimeTarget(base->time, request).value();
        EventTrace trace;
        bool corruptThird = interrupt && base == initial;
        const auto makeAttempt = [&](const EventStore::View& current) {
            record(current);
            const auto fault = corruptThird && current->time.step == 2 ? Fault::imbalance : Fault::none;
            return step(store, current, trace, fault);
        };
        auto sequence = execution::beginSequence(base, target - base->time.step, makeAttempt);
        if (corruptThird) {
            const auto failed = execution::executeSequence(sequence, queue);
            require(!failed && failed.error().reason.contains("balance") &&
                        failed.error().occurrence.area == lowerArea && failed.error().occurrence.interval &&
                        failed.error().occurrence.node < StepGraph::plan.nodes.size() && history.size() == 2 &&
                        store.read() == history.at(1) && sequence.current == store.read() && sequence.remaining == 3 &&
                        !execution::executeSequence(sequence, queue),
                    "imbalanced third step must leave step two intact with a located failure");
            corruptThird = false;
            auto retry = execution::beginSequence(sequence.current, sequence.remaining, makeAttempt);
            require(execution::executeSequence(retry, queue, 1) == ExecutionStatus::paused && retry.remaining == 3 &&
                        retry.active && retry.active->counts.evaluations == 1 && store.read() == history.at(1),
                    "work budget must pause the third step before publication");
            requireCommitted(execution::executeSequence(retry, queue));
            record(retry.current);
        } else {
            requireCommitted(execution::executeSequence(sequence, queue));
            const auto count = target - base->time.step;
            require(sequence.remaining == 0 && trace.boundaries.size() == count && trace.forecasts.size() == count * 2,
                    "expected one accepted interval and two trials for each step");
            for (std::size_t index = 0; index < count; ++index) {
                const auto& first = trace.forecasts.at(2 * index).first;
                const auto& second = trace.forecasts.at(2 * index + 1).first;
                require(first.iteration == 1 && second.iteration == 2 && first.interval == second.interval,
                        "precision must become sufficient exactly at the iteration limit");
            }
            record(sequence.current);
        }
        require(store.read()->time.step == target, "jump missed its target");
    }
    return history;
}

void checkClock(WorkQueue& queue) {
    constexpr auto count = 1'441'551'168'000'000ULL;
    for (const auto divisions : {1'000'000'000ULL, count}) {
        const auto penultimate = time::deepTimeBoundary(divisions - 1, divisions).value();
        const auto last = time::prepareDeepTimeSample(penultimate).value();
        require(last.after.elapsedSeconds == totalSeconds &&
                    (last.after.elapsedSeconds - penultimate.elapsedSeconds) * divisions == totalSeconds &&
                    (divisions != count || last.physical.durationSeconds == 100),
                "wrong final clock spacing");
    }
    const auto day = time::enterDayTime(time::deepTimeBoundary(count, count).value()).value();
    EventStore store{startEvent(day)};
    for (std::uint64_t tick = 1; tick <= 128; ++tick) {
        const auto before = store.read();
        const auto prepared = time::prepareDayTimeSample(before->time, time::ExactSeconds{1, 128}).value();
        EventTrace trace;
        advanceEvent(store, before, prepared, trace, queue);
        const auto after = store.read();
        require(after->time.elapsedSeconds > before->time.elapsedSeconds &&
                    (after->time.elapsedSeconds - totalSeconds) * 128 == tick &&
                    after->matter->fields->revision == tick + 1 && trace.receivers.empty(),
                "lost an exact 1/128 s commitment or evaluated B during sleep");
    }
    compare(store.read()->continuation.independentIntegralJoules, 1, "128 independent contributions J");
}
} // namespace

void checkSteps() {
    WorkQueue queue{3};
    const auto baseline = jumps(queue, {5, 1, 5});
    require(baseline.size() == 7 && baseline.back()->time.mode == time::TimeMode::DeepTime &&
                baseline.back()->time.elapsedSeconds == totalSeconds,
            "jump from six must end on seven");
    for (const auto& alternative :
         {jumps(queue, {2, 2, 1, 1}), jumps(queue, {1, 1, 1, 1, 1, 1}), jumps(queue, {5, 1}, true)}) {
        require(alternative.size() == 6, "jump must retain all five boundaries and the next step");
        for (std::size_t index = 0; index < alternative.size(); ++index) {
            compareSample(alternative[index], baseline[index]);
        }
    }
    EventStore store{startEvent(time::deepTimeBoundary(0, 7).value())};
    const auto base = store.read();
    EventTrace trace;
    auto coarse = step(store, base, trace, Fault::none, 1);
    const auto rejected = executeSample(coarse, queue);
    require(!rejected && rejected.error().reason.contains("feedback limit") &&
                rejected.error().occurrence.iteration == 1 && store.read() == base && trace.boundaries.empty() &&
                trace.forecasts.size() == 1 && trace.forecasts.front().second == 10,
            "balanced trial with poor precision was accepted");
    auto refined = step(store, base, trace, Fault::none, 1, 5);
    requireCommitted(executeSample(refined, queue));
    require(refined.counts.subdivisions == 1 && trace.boundaries.size() == 2, "expected two finer intervals");
    compareSample(store.read(), baseline.front());
    const auto committed = store.read();
    EventTrace cyclic;
    auto loop = step(store, committed, cyclic, Fault::mutualWake, 4);
    const auto failure = executeSample(loop, queue);
    require(!failure && failure.error().reason.contains("feedback limit") && loop.counts.wakes >= 4 &&
                std::ranges::any_of(cyclic.wakes,
                                    [](const auto& wake) {
                                        return wake.first == lowerArea;
                                    }) &&
                std::ranges::any_of(cyclic.wakes,
                                    [](const auto& wake) {
                                        return wake.first == upperArea;
                                    }) &&
                failure.error().occurrence.iteration == 4 && failure.error().occurrence.interval &&
                failure.error().occurrence.node < StepGraph::plan.nodes.size() && store.read() == committed,
            "mutual wakes must exhaust the shared limit without publishing");
    EventTrace recovery;
    auto retry = step(store, committed, recovery);
    requireCommitted(executeSample(retry, queue));
    compareSample(store.read(), baseline.at(1));
    checkClock(queue);
}
} // namespace derivean::engine::test
