#include "CheckActivation.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "calculation-samples/ShortEvent.hpp"
#include <cstdio>

namespace derivean::engine::test {
namespace {
using namespace samples;
using namespace simulation::graph;
using execution::Activation;
using execution::executeSample;
using execution::ExecutionStatus;

Forward propose(const Context& context, const Pulse& pulse) {
    if (pulse.value == 0) {
        return {};
    }
    return {{{1, {context.value.interval, {1, 2}}, lowerArea, upperArea, {{}, pulse.value}}}};
}

Settlement settle(const Stocks& stocks, const Forward& request) {
    return resolve(stocks, request.value);
}

template <class Output, std::uint64_t area> Output signal(const Context& context) {
    return {{{area, {context.value.interval, {1, 2}}}}};
}

auto notifyAfterRepeat(const Context& context, const Previous& previous) {
    Decision<"retry"> decision;
    Alert alert;
    if (previous.value == 0) {
        decision.value.action = CalculationAction::repeat;
    } else {
        alert = signal<Alert, upperArea>(context);
    }
    return std::tuple{decision, Feedback{1}, alert};
}

// This route cannot provide the proposal needed to obtain its own input settlement.
using FeedbackSignal = Changes<"feedbackSignal">;

FeedbackSignal dependentSignal(const Settlement&) {
    return {};
}

using Claims =
    Graph<Source<Context>, Source<Stocks>, Source<Pulse>, Node<"propose", "source", propose>, Publish<Forward>,
          Balance<"award", "joint", settle, Stocks>, Node<"start", "start", signal<Onset, 4>>, Publish<Onset>,
          Wake<Onset, "relay">, Node<"relay", "relay", signal<Reaction, lowerArea>>, Publish<Reaction>,
          Wake<Reaction, "source">, Source<NoFeedback>, Iteration<Previous, NoFeedback, Feedback>,
          Node<"notify", "notify", notifyAfterRepeat>, Publish<Alert>, Wake<Alert, "joint">,
          Node<"dependent", "joint", dependentSignal>, Publish<FeedbackSignal>, Wake<FeedbackSignal, "source">>;

auto beginClaims(EventStore& store, EventTrace& trace, const interval::Interval& root,
                 std::vector<Activation> activations) {
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1).value();
    return execution::beginSample<Claims>(store, base, prepared, EventBindings{prepared.physical, trace, root},
                                          std::move(activations));
}

void checkResult(const EventStore::View& base, const EventStore& store, const EventTrace& trace) {
    const auto accepted = store.read();
    const auto energies = eventEnergies(accepted->matter);
    compare(energies[0], 990, "source energy in J");
    compare(energies[1], 110, "recipient energy in J");
    compare(trace.sentJoules, 10, "approved transfer in J");
    require(accepted->matter->fields->revision == base->matter->fields->revision + 1 &&
                accepted->time.elapsedSeconds == base->time.elapsedSeconds + 1,
            "a 10 J allocation must publish one revision and advance exactly one second");
}

void checkMissingBalance(WorkQueue& workers) {
    EventStore store{startEvent(firstDay(), 1)};
    const auto base = store.read();
    const auto root = interval::rootInterval(1);
    EventTrace trace;
    auto missing =
        beginClaims(store, trace, root, {{1, "source", lowerArea, root}, {1, "joint", upperArea, root, true}});
    const auto result = executeSample(missing, workers);
    require(!result && result.error().reason.contains("balance") &&
                Claims::plan.nodes.at(result.error().occurrence.node).name == "propose" &&
                result.error().occurrence.area == lowerArea && result.error().occurrence.interval == root &&
                missing.counts.evaluations == 1 && missing.counts.acceptedIntervals == 0 && store.read() == base &&
                trace.boundaries.empty(),
            "a 10 J proposal without a completed balance must fail at the producer before publication");
    auto retry = beginClaims(store, trace, root, {{1, "source", lowerArea, root}, {1, "joint", upperArea, root}});
    requireCommitted(executeSample(retry, workers));
    checkResult(base, store, trace);
}

void checkRetainedAttempt(WorkQueue& workers) {
    EventStore store{startEvent(firstDay(), 1)};
    const auto base = store.read();
    const auto root = interval::rootInterval(1);
    EventTrace trace;
    auto valid = beginClaims(store, trace, root, {{1, "source", lowerArea, root}, {1, "joint", upperArea, root}});
    require(executeSample(valid, workers, 1) == ExecutionStatus::paused, "expected pause after proposing 10 J");
    auto invalid =
        beginClaims(store, trace, root, {{1, "source", lowerArea, root, true}, {1, "joint", upperArea, root}});
    const auto refused = executeSample(invalid, workers);
    require(!refused && refused.error().reason.contains("producer") &&
                Claims::plan.nodes.at(refused.error().occurrence.node).name == "award" &&
                refused.error().occurrence.area == upperArea && refused.error().occurrence.interval == root &&
                invalid.counts.evaluations == 0 && !invalid.lease && store.isActive(valid.lease) &&
                store.read() == base,
            "an unreachable producer revoked the paused sample");
    requireCommitted(executeSample(valid, workers));
    checkResult(base, store, trace);
}

void checkSleepingGroup(WorkQueue& workers) {
    EventStore store{startEvent(firstDay(), 1)};
    const auto base = store.read();
    const auto root = interval::rootInterval(1);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    EventTrace trace;
    auto asleep =
        beginClaims(store, trace, root, {{2, "source", lowerArea, root}, {1, "joint", upperArea, firstHalf, true}});
    const auto rejected = executeSample(asleep, workers);
    require(!rejected, "entirely inactive group was accepted");
    const auto& occurrence = rejected.error().occurrence;
    require(occurrence.group == 1 && occurrence.area == upperArea && occurrence.interval == firstHalf &&
                occurrence.iteration == 1 && occurrence.generation == 1 && occurrence.node == noIndex &&
                rejected.error().reason.contains("no active") && store.read() == base,
            std::format("expected sleeping group 1 area 2 in first half, got group {} area {}", occurrence.group,
                        occurrence.area));
}

void checkReachable(WorkQueue& workers) {
    const auto root = interval::rootInterval(1);
    for (bool wakeProducer : {false, true}) {
        EventStore store{startEvent(firstDay(), 1)};
        const auto base = store.read();
        EventTrace trace;
        std::vector<Activation> roots{{1, "joint", upperArea, root, !wakeProducer}};
        if (wakeProducer) {
            roots.push_back({1, "start", 3, root});
        } else {
            roots.push_back({1, "source", lowerArea, root});
            roots.push_back({1, "notify", 3, root});
        }
        auto attempt = beginClaims(store, trace, root, std::move(roots));
        requireCommitted(executeSample(attempt, workers));
        require(attempt.counts.wakes == (wakeProducer ? 2 : 1) && attempt.counts.repetitions == (wakeProducer ? 0 : 1),
                "missing runtime wake or repeat in allocation");
        checkResult(base, store, trace);
    }
    EventStore idle{startEvent(firstDay(), 0)};
    const auto base = idle.read();
    EventTrace trace;
    auto empty = beginClaims(idle, trace, root, {{1, "source", lowerArea, root}});
    requireCommitted(executeSample(empty, workers));
    require(trace.sentJoules == 0 && eventEnergies(idle.read()->matter) == eventEnergies(base->matter),
            "an empty request list needs no balance evaluation");
}

} // namespace

bool checkActivation() {
    bool passed = true;
    for (std::size_t threads : {1, 4}) {
        WorkQueue workers{threads};
        for (auto check : {checkMissingBalance, checkRetainedAttempt, checkSleepingGroup, checkReachable}) {
            try {
                check(workers);
            } catch (const std::exception& failure) {
                std::fprintf(stderr, "Activation with %zu threads failed: %s\n", threads, failure.what());
                passed = false;
            }
        }
    }
    if (passed) {
        std::puts("Activation | balance coverage, paused lease, sleeping group, wake chain and repeat PASS");
    }
    return passed;
}
} // namespace derivean::engine::test
