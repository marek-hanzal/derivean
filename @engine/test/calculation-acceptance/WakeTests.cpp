#include "CompletionOrder.hpp"
#include "Expect.hpp"
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test {
namespace {
using namespace samples;
using namespace simulation::graph;
using interval::Interval;
using interval::IntervalPosition;
using interval::LocalCoordinate;
using First = Field<"firstSignal", Quantity::changes, Scope::region, Origin::committed>;
using Second = Field<"secondSignal", Quantity::changes, Scope::region, Origin::committed>;
using Arrivals = Field<"arrivals", Quantity::changes, Scope::region, Origin::committed>;
using FirstContribution = Changes<"firstContribution">;
using SecondContribution = Changes<"secondContribution">;
using Release = Changes<"release">;
using Withdrawal = Request<"withdrawal", Stocks>;

FirstContribution first(const First& signal) {
    return {signal.value};
}

SecondContribution second(const Second& signal) {
    return {signal.value};
}

// The same effect can be described by both sides of a boundary. Preserve both descriptions on the same wake route.
Release emit(const FirstContribution& left, const SecondContribution& right) {
    Release result{left.value};
    result.value.append_range(right.value);
    return result;
}

Withdrawal onArrival(const Arrivals& events) {
    Withdrawal result;
    for (const auto& event : events.value) {
        result.value.push_back({1, event.position, lowerArea, event.area, {{}, 1}});
    }
    return result;
}

Settlement accept(const Stocks& stocks, const Withdrawal& request) {
    return resolve(stocks, request.value);
}

using WakeGraph =
    Graph<Source<First>, Source<Second>, Source<Arrivals>, Source<Stocks>, Node<"first", "send", first>,
          Node<"second", "send", second>, Node<"emit", "send", emit>, Publish<Release>, Wake<Release, "receive">,
          Node<"receive", "receive", onArrival>, Balance<"approve", "receive", accept, Stocks>>;

struct WakeBindings : EventBindings {
    First left;
    Second right;
    std::vector<IntervalPosition>& delivered;

    using EventBindings::read;

    std::expected<First, std::string> read(std::type_identity<First>, const EventState&,
                                           const execution::Occurrence&) const {
        return left;
    }

    std::expected<Second, std::string> read(std::type_identity<Second>, const EventState&,
                                            const execution::Occurrence&) const {
        return right;
    }

    std::expected<Arrivals, std::string> read(std::type_identity<Arrivals>, const EventState&,
                                              const execution::Occurrence& occurrence) const {
        Arrivals signals;
        for (const auto& position : occurrence.arrivals) {
            signals.value.push_back({occurrence.area, position});
        }
        return signals;
    }

    void observe(const Withdrawal& withdrawal, const execution::Occurrence&) const {
        for (const auto& request : withdrawal.value) {
            delivered.push_back(request.position);
        }
    }
};

void checkRoute(OrderedBatches& queue, const Interval& source, const Interval& receiver, const IntervalPosition& change,
                const std::optional<IntervalPosition>& other, const std::vector<LocalCoordinate>& expected) {
    EventStore store{startEvent(firstDay())};
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1).value();
    EventTrace trace;
    std::vector<IntervalPosition> delivered;
    WakeBindings bindings{{prepared.physical, trace, source}, First{{{upperArea, change}}}, {}, delivered};
    if (other) {
        bindings.right.value.push_back({upperArea, *other});
    }
    auto attempt = execution::beginSample<WakeGraph>(
        store, base, prepared, bindings, {{1, "send", lowerArea, source}, {1, "receive", upperArea, receiver, true}});
    requireCommitted(execution::executeSample(attempt, queue));
    require(delivered.size() == expected.size() && trace.wakes.size() == expected.size(),
            "lost or duplicated an interval wake");
    for (std::size_t index = 0; index < delivered.size(); ++index) {
        require(delivered[index].interval == receiver && delivered[index].coordinate == expected[index] &&
                    trace.wakes[index].first == upperArea,
                "recipient location, order or spacing changed");
    }
    const auto energies = eventEnergies(store.read()->matter);
    compare(energies.front(), 1000.0 - expected.size(), "source after wakes J");
    compare(energies.back(), 100.0 + expected.size(), "recipient after wakes J");
    compare(trace.sentJoules, static_cast<double>(expected.size()), "approved once per position J");
    if (delivered.size() == 2) {
        const auto earlier = interval::transferPosition(delivered.front(), source).value().coordinate;
        const auto later = interval::transferPosition(delivered.back(), source).value().coordinate;
        require(earlier == LocalCoordinate{1, 400} && later == LocalCoordinate{1, 200} && earlier < later &&
                    later < LocalCoordinate{1, 1},
                "deep wake round trip must retain a 1/400 gap");
    }
}
} // namespace

void checkWakeRoutes() {
    const auto root = interval::rootInterval(1);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    auto source = root;
    auto receiver = root;
    for (int level = 0; level < 3; ++level) {
        source = interval::intervalPart(source, 999999, 1000000).value();
    }
    for (int level = 0; level < 2; ++level) {
        receiver = interval::intervalPart(receiver, 999999999, 1000000000).value();
    }
    const auto firstQuarter = interval::intervalPart(receiver, 0, 4).value();
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers{threads};
        for (const auto order : {CompletionOrder::forward, CompletionOrder::reverse, CompletionOrder::unrestricted}) {
            OrderedBatches queue{workers, order};
            checkRoute(queue, firstHalf, interval::intervalPart(root, 1, 5).value(), {firstHalf, {3, 5}}, std::nullopt,
                       {{1, 2}});
            checkRoute(queue, firstHalf, interval::intervalPart(root, 2, 5).value(), {firstHalf, {1, 1}},
                       IntervalPosition{secondHalf, {0, 1}}, {{1, 2}});
            checkRoute(queue, source, firstQuarter, {source, {1, 200}}, IntervalPosition{source, {1, 400}},
                       {{1, 100}, {1, 50}});
            require(queue.largestBatch >= 2, "wake contributions must run in a common batch");
        }
    }
}
} // namespace derivean::engine::test
