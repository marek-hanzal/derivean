#include "ExecutionControl.hpp"
#include <cstdio>

namespace derivean::engine::test {
namespace {
using namespace control;
using Arrival = Field<"arrivals", Quantity::changes, Scope::region>;
using Withdrawn = Field<"temporary", Quantity::changes, Scope::region>;
using Start = Energy<"seed", Origin::committed>;
using Earlier = Energy<"earlier", Origin::previous>;
using Later = Energy<"later">;
using Discarded = Energy<"discarded">;

auto send(const Previous& previous, const Context& context) {
    Arrival arrivals;
    Withdrawn withdrawn;
    Decision decision{};
    const auto& frame = context.value.interval;
    if (previous.value == 0) {
        withdrawn.value.push_back({9, interval::bindPosition(frame, {0, 1}).value()});
        decision.value.action = CalculationAction::repeat;
    } else {
        const auto first = interval::intervalPart(frame, 0, 2).value();
        const auto second = interval::intervalPart(frame, 1, 2).value();
        arrivals.value = {{8, {second, {0, 1}}}, {8, {first, {3, 5}}}, {8, {first, {1, 1}}}};
    }
    return std::tuple{arrivals, withdrawn, decision, Next{1}};
}

Later debit(const Earlier& earlier) {
    return {earlier.value};
}

Discarded cancelled(const Context&) {
    return {999};
}

using Delayed = Graph<Source<Context>, Source<Initial>, Source<Start>, Iteration<Previous, Initial, Next>,
                      Iteration<Earlier, Start, Later>, Node<"send", "start", send>, Node<"receive", "later", debit>,
                      Node<"discard", "trial", cancelled>, Publish<Arrival>, Publish<Withdrawn>, Wake<Arrival, "later">,
                      Wake<Withdrawn, "trial">>;

struct LateBindings : ControlBindings {
    using ControlBindings::apply;
    using ControlBindings::observe;
    using ControlBindings::read;

    std::expected<Start, std::string> read(std::type_identity<Start>, const State&,
                                           const execution::Occurrence& entry) const {
        if (entry.area != 8 || entry.iteration != 2 || entry.arrivals.size() != 2 ||
            entry.arrivals[0].coordinate != interval::LocalCoordinate{3, 10} ||
            entry.arrivals[1].coordinate != interval::LocalCoordinate{1, 2}) {
            return std::unexpected("lost ordered changes on first wake");
        }
        return Start{7};
    }

    void observe(const Discarded& output, const execution::Occurrence&) const {
        trace.trials.push_back(output.value);
    }

    std::expected<void, std::string> apply(const Discarded&, State&, const execution::Occurrence&) const {
        return std::unexpected("a withdrawn wake still had a consequence");
    }

    std::expected<void, std::string> apply(const Later& value, State& state, const execution::Occurrence&) const {
        state.continuation.separateJoules = value.value;
        return {};
    }
};

using Echo = Field<"echo", Quantity::changes, Scope::region>;

template <bool returnToRoot> auto initiate(const Previous& previous, const Context& context) {
    Arrival toRelay;
    Withdrawn toReceiver;
    const auto position = interval::bindPosition(context.value.interval, {1, 4}).value();
    if (!returnToRoot || previous.value == 0) {
        toRelay.value.push_back({8, position});
    }
    if constexpr (!returnToRoot) {
        toReceiver.value.push_back({9, position});
    }
    return std::tuple{toRelay, toReceiver, Next{1}};
}

template <bool returnToRoot> Echo respond(const Context& context) {
    return {{{returnToRoot ? 7U : 9U, interval::bindPosition(context.value.interval, {1, 2}).value()}}};
}

template <bool returnToRoot>
using Relayed = Graph<Source<Context>, Source<Initial>, Iteration<Previous, Initial, Next>,
                      Node<"initiate", "start", initiate<returnToRoot>>, Node<"relay", "relay", respond<returnToRoot>>,
                      Node<"receive", "receiver", independent>, Publish<Arrival>, Wake<Arrival, "relay">,
                      Publish<Withdrawn>, Wake<Withdrawn, "receiver">, Publish<Echo>,
                      std::conditional_t<returnToRoot, Wake<Echo, "start">, Wake<Echo, "receiver">>>;

struct RelayBindings : ControlBindings {
    std::vector<std::pair<execution::Occurrence, execution::Occurrence>>& deliveries;

    void woke(const execution::Occurrence& sender, const execution::Occurrence& target,
              const interval::IntervalPosition& position) const {
        if (position.coordinate == interval::LocalCoordinate{1, 2}) {
            deliveries.emplace_back(sender, target);
        }
    }
};

template <bool returnToRoot> bool checkRelay(WorkQueue& workers, std::uint64_t limit) {
    using Plan = Relayed<returnToRoot>;
    Store store(initialSample());
    const auto base = store.read();
    const auto prepared = chronology::prepareDayTimeSample(base->time, 1).value();
    const auto root = interval::rootInterval(1);
    Trace trace;
    std::vector<std::pair<execution::Occurrence, execution::Occurrence>> deliveries;
    auto attempt =
        execution::beginSample<Plan>(store, base, prepared, RelayBindings{{prepared.physical, trace}, deliveries},
                                     {{2, "start", 7, root}}, {limit, 0});
    const auto result = execution::executeSample(attempt, workers);
    if (deliveries.size() == 1) {
        const auto& [sender, target] = deliveries.front();
        const bool origin = sender.interval == root && sender.group == 2 && sender.area == 8 &&
                            sender.node < Plan::plan.nodes.size() && Plan::plan.nodes[sender.node].name == "relay" &&
                            sender.generation == 1 && sender.iteration == 1 && sender.arrivals.size() == 1 &&
                            sender.arrivals.front().coordinate == interval::LocalCoordinate{1, 4};
        const bool arrival =
            target.interval == root && target.group == 2 && target.iteration == 2 && target.generation == 2;
        if constexpr (returnToRoot) {
            // The second pass retracts the wake. A third pass must retain Next{1} and run only the root.
            if (limit >= 3 && origin && arrival && target.area == 7 &&
                result == execution::ExecutionStatus::committed && attempt.counts.repetitions == 2 &&
                attempt.counts.evaluations == 4 && store.read()->continuation == base->continuation &&
                store.read()->time == prepared.after) {
                return true;
            }
            if (limit == 2 && origin && arrival && target.area == 7 && !result &&
                result.error().reason.contains("feedback limit") && store.read() == base) {
                const auto& failure = result.error().occurrence;
                if (failure.node == target.node && failure.area == target.area && failure.interval == root &&
                    failure.group == 2 && failure.iteration == 2 && failure.generation == 2) {
                    return true;
                }
            }
        } else if (origin && arrival && target.area == 9 && target.arrivals.size() == 2 &&
                   result == execution::ExecutionStatus::committed && attempt.counts.repetitions == 1 &&
                   store.read()->continuation.separateJoules == 3) {
            return true;
        }
    }
    std::fprintf(stderr,
                 "Expected one feedback delivery from area 8 in group 2 to %s on pass 2, limit %llu, "
                 "got %zu deliveries and %llu repetitions (%s)\n",
                 returnToRoot ? "root" : "automatic receiver", static_cast<unsigned long long>(limit),
                 deliveries.size(), static_cast<unsigned long long>(attempt.counts.repetitions),
                 result ? "committed" : result.error().reason.c_str());
    return false;
}

template <bool wrongArea> auto notifyOnce(const Previous& previous, const Context& context) {
    Arrival changes;
    if (previous.value == 0) {
        const auto position = wrongArea ? interval::LocalCoordinate{1, 2} : interval::LocalCoordinate{3, 4};
        changes.value.push_back(
            {wrongArea ? 99U : 1U, interval::bindPosition(context.value.interval, position).value()});
    }
    return std::tuple{changes, Next{1}};
}

template <bool wrongArea> bool checkInvalidDelivery(WorkQueue& workers, std::uint64_t limit) {
    using Plan = Graph<Source<Context>, Source<Initial>, Iteration<Previous, Initial, Next>,
                       Node<"receive", "receiver", independent>, Node<"send", "sender", notifyOnce<wrongArea>>,
                       Publish<Arrival>, Wake<Arrival, "receiver">>;
    Store store(initialSample());
    const auto base = store.read();
    const auto prepared = chronology::prepareDayTimeSample(base->time, 1).value();
    const auto root = interval::rootInterval(1);
    const auto frame = interval::intervalPart(root, 0, 2).value();
    Trace trace;
    auto attempt = execution::beginSample<Plan>(store, base, prepared, ControlBindings{prepared.physical, trace},
                                                {{1, "receiver", 1, frame}, {1, "sender", 2, root}}, {limit, 0});
    const auto result = execution::executeSample(attempt, workers);
    const auto expected =
        wrongArea ? "wake area conflicts with recipient binding" : "wake outside receiving interval or unrepresentable";
    if (!result && result.error().reason == expected && !attempt.counts.repetitions && store.read() == base) {
        const auto& location = result.error().occurrence;
        if (location.iteration == 1 && location.area == (wrongArea ? 2 : 1) &&
            location.interval == (wrongArea ? root : frame) && location.node < Plan::plan.nodes.size() &&
            Plan::plan.nodes[location.node].name == (wrongArea ? "send" : "receive")) {
            return true;
        }
    }
    std::fprintf(stderr, "Expected first-pass rejection (%s) with limit %llu, got %s after %llu repeats\n", expected,
                 static_cast<unsigned long long>(limit), result ? "commit" : result.error().reason.c_str(),
                 static_cast<unsigned long long>(attempt.counts.repetitions));
    return false;
}
} // namespace

bool checkWakeIteration() {
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers(threads);
        bool valid = true;
        for (const auto limit : {1U, 4U}) {
            valid &= checkInvalidDelivery<true>(workers, limit);
            valid &= checkInvalidDelivery<false>(workers, limit);
        }
        valid &= checkRelay<false>(workers, 2);
        for (const auto limit : {2U, 3U, 4U}) {
            valid &= checkRelay<true>(workers, limit);
        }
        if (!valid) {
            return false;
        }
    }
    Store store(initialSample());
    const auto base = store.read();
    const auto prepared = chronology::prepareDayTimeSample(base->time, 1).value();
    Trace trace;
    const auto root = interval::rootInterval(1);
    auto attempt = execution::beginSample<Delayed>(store, base, prepared, LateBindings{{prepared.physical, trace}},
                                                   {{2, "start", 7, root}}, {2, 0});
    WorkQueue queue(2);
    const auto result = execution::executeSample(attempt, queue);
    if (!result || trace.trials != std::vector{999.0} || store.read()->continuation.separateJoules != 7 ||
        attempt.counts.wakes != 3 || attempt.counts.repetitions != 1) {
        std::fprintf(
            stderr,
            "Late activation expected 7 J, 3 wakes and 1 repetition, got %.1f J, %llu wakes, %llu repetitions: %s\n",
            store.read()->continuation.separateJoules, static_cast<unsigned long long>(attempt.counts.wakes),
            static_cast<unsigned long long>(attempt.counts.repetitions),
            result ? "incorrect state" : result.error().reason.c_str());
        return false;
    }
    return true;
}
} // namespace derivean::engine::test
