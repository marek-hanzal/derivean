#pragma once
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test::steps {
using namespace samples;
using namespace simulation::graph;
namespace time = simulation::time;
using Maximum = Energy<"maximumPerInterval", Origin::committed>;
using Excitation = Field<"excitation", Quantity::changes, Scope::region, Origin::committed>;
enum class Fault { none, imbalance, mutualWake };

// The two coupled controls alternate wake positions forever under an injected nonconvergent input.
template <typename Output, std::uint64_t recipient> Output reflect(const Excitation& excitation) {
    Output changes;
    for (const auto& change : excitation.value) {
        const auto coordinate = change.position.coordinate == interval::LocalCoordinate{1, 3}
                                    ? interval::LocalCoordinate{2, 3}
                                    : interval::LocalCoordinate{1, 3};
        changes.value.push_back({recipient, {change.position.interval, coordinate}});
    }
    return changes;
}

// Fixed 10 J control per main step. Resolving the estimate to 5 J may require a repeat or two shorter intervals.
inline auto estimate(const Context& context, const Sample& sample, const Previous& previous, const Maximum& maximum) {
    const auto fraction =
        context.value.physicalInterval.durationSeconds / sample.value.physicalInterval.durationSeconds;
    const auto joules = (10 * fraction).convert_to<double>();
    Decision<"precision"> decision;
    if (std::abs(joules - previous.value) > context.value.requestedAccuracy) {
        if (joules > maximum.value) {
            decision.value = {CalculationAction::split, interval::bindPosition(context.value.interval, {1, 2}).value()};
        } else {
            decision.value.action = CalculationAction::repeat;
        }
    }
    return std::tuple{Feedback{joules}, decision,
                      Forward{{{1, {context.value.interval, {1, 1}}, lowerArea, upperArea, {{}, joules}}}}};
}

inline Settlement settleStep(const Stocks& stocks, const Forward& proposal) {
    return resolve(stocks, proposal.value);
}

using StepGraph =
    Graph<Source<Context>, Source<Maximum>, Source<Excitation>, Node<"send", "step", reflect<Onset, upperArea>>,
          Publish<Onset>, Wake<Onset, "neighbor">, Node<"reflect", "neighbor", reflect<Reaction, lowerArea>>,
          Publish<Reaction>, Wake<Reaction, "step">, Source<Sample>, Source<NoFeedback>, Source<Stocks>,
          Iteration<Previous, NoFeedback, Feedback>, Node<"estimate", "step", estimate>,
          Balance<"settle", "step", settleStep, Stocks>>;

struct StepBindings : EventBindings {
    Fault fault;
    double maximumJoules;
    using EventBindings::apply;
    using EventBindings::observe;
    using EventBindings::read;

    void observe(const Settlement& result, const execution::Occurrence& occurrence) const {
        if (result.value.balance.before != result.value.balance.after) {
            throw std::runtime_error("unbalanced settlement before precision check");
        }
        trace.forecasts.emplace_back(occurrence, approvedJoules(result, lowerArea));
    }

    std::expected<Maximum, std::string> read(std::type_identity<Maximum>, const EventState&,
                                             const execution::Occurrence&) const {
        return Maximum{maximumJoules};
    }

    std::expected<Excitation, std::string> read(std::type_identity<Excitation>, const EventState&,
                                                const execution::Occurrence& occurrence) const {
        if (fault != Fault::mutualWake) {
            return Excitation{};
        }
        const auto last = occurrence.arrivals.empty() ? interval::IntervalPosition{occurrence.interval, {0, 1}}
                                                      : occurrence.arrivals.back();
        return Excitation{{{occurrence.area, last}}};
    }

    std::expected<Context, std::string> read(std::type_identity<Context> port, const EventState& state,
                                             const execution::Occurrence& occurrence) const {
        auto result = EventBindings::read(port, state, occurrence);
        if (result) {
            result->value.requestedAccuracy = 5;
        }
        return result;
    }

    std::expected<void, std::string> apply(const Settlement& result, EventState& state,
                                           const execution::Occurrence& occurrence) const {
        auto outcome = EventBindings::apply(result, state, occurrence);
        state.continuation.receivedJoules += approvedJoules(result, lowerArea);
        if (fault == Fault::imbalance) {
            state.points.front().internalEnergyJoules += 1;
        }
        return outcome;
    }
};

inline auto prepareStep(EventStore& store, const EventStore::View& base, const time::PreparedSample& prepared,
                        EventTrace& trace, Fault fault, std::uint64_t iterations, double maximumJoules) {
    const auto root = interval::rootInterval(base->matter->fields->revision);
    return execution::beginSample<StepGraph>(
        store, base, prepared, StepBindings{{prepared.physical, trace, root}, fault, maximumJoules},
        {{1, "step", lowerArea, root}, {1, "neighbor", upperArea, root}}, {iterations, 1});
}

inline auto step(EventStore& store, const EventStore::View& base, EventTrace& trace, Fault fault = Fault::none,
                 std::uint64_t iterations = 2, double maximumJoules = 10) {
    return prepareStep(store, base, time::prepareDeepTimeSample(base->time).value(), trace, fault, iterations,
                       maximumJoules);
}
} // namespace derivean::engine::test::steps
