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
} // namespace

bool checkWakeIteration() {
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
