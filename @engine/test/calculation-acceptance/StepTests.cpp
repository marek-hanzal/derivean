#include "Expect.hpp"
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test {
namespace {
using namespace samples;
using namespace simulation::graph;
namespace time = simulation::time;
using execution::executeSample;
using execution::ExecutionStatus;
constexpr std::uint64_t totalSeconds = 144'155'116'800'000'000;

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
auto estimate(const Context& context, const Sample& sample, const Previous& previous, const Maximum& maximum) {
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

Settlement settleStep(const Stocks& stocks, const Forward& proposal) {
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
    using EventBindings::read;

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

auto step(EventStore& store, const EventStore::View& base, EventTrace& trace, Fault fault = Fault::none,
          std::uint64_t iterations = 2, double maximumJoules = 10) {
    const auto prepared = time::prepareDeepTimeSample(base->time).value();
    const auto root = interval::rootInterval(base->matter->fields->revision);
    return execution::beginSample<StepGraph>(
        store, base, prepared, StepBindings{{prepared.physical, trace, root}, fault, maximumJoules},
        {{1, "step", lowerArea, root}, {1, "neighbor", upperArea, root}}, {iterations, 1});
}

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
    for (const int request : requests) {
        const auto target = time::deepTimeTarget(store.read()->time, request).value();
        while (store.read()->time.step < target) {
            const auto before = store.read();
            const auto index = before->time.step + 1;
            if (interrupt && index == 3) {
                EventTrace bad;
                auto attempt = step(store, before, bad, Fault::imbalance);
                const auto failed = executeSample(attempt, queue);
                require(!failed && failed.error().reason.contains("balance") &&
                            failed.error().occurrence.area == lowerArea && failed.error().occurrence.interval &&
                            failed.error().occurrence.node < StepGraph::plan.nodes.size() &&
                            store.read() == history.at(1) && store.read()->time.step == 2,
                        "imbalanced third step must leave step two intact with a located failure");
            }
            EventTrace trace;
            auto attempt = step(store, before, trace);
            if (interrupt && index == 3) {
                require(executeSample(attempt, queue, 1) == ExecutionStatus::paused && store.read() == before,
                        "work budget must pause the third step before publication");
            }
            requireCommitted(executeSample(attempt, queue));
            const auto current = store.read();
            require(attempt.counts.repetitions == 1 && current->time.step == index &&
                        current->time.elapsedSeconds * 7 == totalSeconds * index &&
                        current->matter->fields->revision == index + 1,
                    "unexpected accepted Deep Time boundary");
            const auto energies = eventEnergies(current->matter);
            compare(energies[0], 1000 - 10 * index, "A after jump J");
            compare(energies[1], 100 + 10 * index, "B after jump J");
            compare(current->continuation.receivedJoules, 10 * index, "received after jump J");
            history.push_back(current);
        }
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
                rejected.error().occurrence.iteration == 1 && store.read() == base && trace.boundaries.empty(),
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
