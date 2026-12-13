#include "CompletionOrder.hpp"
#include "Expect.hpp"
#include "WakeBindings.hpp"

namespace derivean::engine::test {
namespace {
using namespace wakes;
using simulation::time::ExactSeconds;
using Separate = Field<"separate", Quantity::changes, Scope::region, Origin::committed>;
using Revised = Field<"revised", Quantity::changes, Scope::region, Origin::committed>;
using Relay = Changes<"relay">;
using OtherCause = Changes<"otherCause">;

auto initiate(const First& trial, const Second& corrected, const Previous& previous) {
    Decision<"retry"> retry;
    if (previous.value == 0) {
        retry.value.action = CalculationAction::repeat;
    }
    return std::tuple{Onset{previous.value == 0 ? trial.value : corrected.value}, Feedback{1}, retry};
}

// A second source can first reach the recipient after its evaluation in the same batch.
// Its earlier position remains legitimate even if the initiating source moves later.
Relay passAlong(const Separate& trial, const Revised& corrected, const Previous& previous) {
    return {previous.value == 0 ? trial.value : corrected.value};
}

OtherCause notify(const Relay& signals) {
    return {signals.value};
}

// A single 4 W transfer lasts from the first arrival until the end of the sample.
// The echo is a separate notification of the same event, never another transfer.
auto react(const Arrivals& signals, const Context& context) {
    Reaction reaction;
    Withdrawal withdrawal;
    if (!signals.value.empty()) {
        const auto& change = signals.value.front();
        const auto tail = interval::subinterval(change.position.interval, change.position.coordinate, {1, 1}).value();
        const auto remaining = simulation::time::physicalInterval(context.value.physicalInterval, tail).value();
        // These controls use small binary fractions of a second, which convert exactly.
        const auto joules = 4 * numerator(remaining.durationSeconds).convert_to<double>() /
                            denominator(remaining.durationSeconds).convert_to<double>();
        reaction.value.push_back({3, change.position});
        withdrawal.value.push_back({1, change.position, lowerArea, change.area, {{}, joules}});
    }
    return std::tuple{reaction, withdrawal};
}

Alert reflect(const Arrivals& signals) {
    Alert echo;
    for (const auto& change : signals.value) {
        echo.value.push_back({upperArea, change.position});
    }
    return echo;
}

using WakeCycle =
    Graph<Source<First>, Source<Second>, Source<Arrivals>, Source<Stocks>, Source<NoFeedback>, Source<Separate>,
          Source<Revised>, Source<Context>, Iteration<Previous, NoFeedback, Feedback>,
          Node<"initiate", "source", initiate>, Publish<Feedback>, Publish<Onset>, Wake<Onset, "recipient">,
          Node<"pass", "separate", passAlong>, Node<"notify", "separate", notify>, Publish<OtherCause>,
          Wake<OtherCause, "recipient">, Node<"react", "recipient", react>,
          Balance<"approve", "recipient", accept, Stocks>, Publish<Reaction>, Wake<Reaction, "echo">,
          Node<"reflect", "echo", reflect>, Publish<Alert>, Wake<Alert, "recipient">>;

using Positions = std::vector<LocalCoordinate>;

struct CycleEvidence {
    Positions initialDirect;
    Positions initialDelayed;
    Positions accepted;
    Positions approved;
    std::uint64_t settlementGeneration = 0;
};

struct CycleBindings : WakeBindings {
    Separate separate;
    Revised revised;
    CycleEvidence& evidence;
    using WakeBindings::apply;
    using WakeBindings::observe;
    using WakeBindings::read;

    template <typename Signals>
        requires(std::same_as<Signals, Onset> || std::same_as<Signals, OtherCause>)
    void observe(const Signals& signals, const execution::Occurrence& entry) const {
        if (entry.iteration == 1) {
            auto& initial = std::same_as<Signals, Onset> ? evidence.initialDirect : evidence.initialDelayed;
            for (const auto& change : signals.value) {
                initial.push_back(interval::positionIdentity(change.position).value().coordinate);
            }
        }
    }

    std::expected<Separate, std::string> read(std::type_identity<Separate>, const EventState&,
                                              const execution::Occurrence&) const {
        return separate;
    }

    std::expected<Revised, std::string> read(std::type_identity<Revised>, const EventState&,
                                             const execution::Occurrence&) const {
        return revised;
    }

    void observe(const Settlement& result, const execution::Occurrence& entry) const {
        evidence.settlementGeneration = entry.generation;
        evidence.approved.clear();
        for (const auto& transfer : result.value.approved) {
            evidence.approved.push_back(interval::positionIdentity(transfer.position).value().coordinate);
        }
    }

    std::expected<void, std::string> apply(const Withdrawal&, EventState&, const execution::Occurrence& entry) const {
        if (evidence.settlementGeneration != entry.generation) {
            return std::unexpected("accepted a request without its own settlement");
        }
        for (const auto& arrival : entry.arrivals) {
            evidence.accepted.push_back(interval::positionIdentity(arrival).value().coordinate);
        }
        return {};
    }
};

struct Cause {
    Positions trial;
    Positions corrected;
};

struct CycleCase {
    std::string_view name;
    Cause direct;
    Cause delayed;
    Positions acceptedArrivals;
    double expectedJoules;
    ExactSeconds durationSeconds{1};
};

std::vector<CycleCase> cycleCases() {
    constexpr LocalCoordinate midpoint{1, 2};
    constexpr LocalCoordinate later{3, 4};
    const Cause steadyEarly{{midpoint}, {midpoint}};
    const Cause steadyLate{{later}, {later}};
    const Cause shifted{{midpoint}, {later}};
    const Cause removed{{midpoint}, {}};

    // The first three cases keep the original 1 J control. Repeated positions in acceptedArrivals
    // come from distinct live routes, including the back edge from the reflecting recipient.
    return {
        {"absent", {}, {}, {}, 0, {1, 2}},
        {"withdrawn", removed, {}, {}, 0, {1, 2}},
        {"persistent", steadyEarly, {}, {midpoint, midpoint}, 1, {1, 2}},
        {"steady later", steadyLate, {}, {later, later}, 1},
        {"shifted later", shifted, {}, {later, later}, 1},
        {"partly withdrawn", {{midpoint, later}, {later}}, {}, {later, later}, 1},
        {"shifted earlier", {{later}, {midpoint}}, {}, {midpoint, midpoint}, 2},
        {"separate earlier cause", steadyLate, steadyEarly, {midpoint, midpoint, later}, 2},
        {"separate cause at old position", shifted, steadyEarly, {midpoint, midpoint, later}, 2},
        {"only separate cause survives", removed, steadyLate, {later, later}, 1},
        {"direct earlier cause", steadyEarly, shifted, {midpoint, midpoint, later}, 2},
        {"delayed shift", steadyLate, shifted, {later, later, later}, 1},
        {"delayed withdrawal", steadyLate, removed, {later, later}, 1},
    };
}

void checkCycle(OrderedBatches& queue, const CycleCase& scenario, std::size_t budget) {
    EventStore store{startEvent(firstDay())};
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, scenario.durationSeconds).value();
    const auto root = interval::rootInterval(base->matter->fields->revision);
    EventTrace trace;
    std::vector<IntervalPosition> delivered;
    CycleEvidence evidence;
    CycleBindings bindings{{{prepared.physical, trace, root}, {}, {}, delivered}, {}, {}, evidence};
    const auto bind = [&](auto& signals, const Positions& positions) {
        for (const auto& position : positions) {
            signals.value.push_back({upperArea, {root, position}});
        }
    };
    bind(bindings.left, scenario.direct.trial);
    bind(bindings.right, scenario.direct.corrected);
    bind(bindings.separate, scenario.delayed.trial);
    bind(bindings.revised, scenario.delayed.corrected);
    auto attempt = execution::beginSample<WakeCycle>(store, base, prepared, bindings,
                                                     {{1, "source", lowerArea, root},
                                                      {1, "recipient", upperArea, root, true},
                                                      {1, "echo", 3, root, true},
                                                      {1, "separate", 4, root}});
    auto status = execution::executeSample(attempt, queue, budget);
    while (status == execution::ExecutionStatus::paused) {
        require(store.read() == base, "a trial wake escaped during suspension");
        status = execution::executeSample(attempt, queue, budget);
    }
    requireCommitted(status);
    const auto after = store.read();
    const auto energies = eventEnergies(after->matter);
    const auto expected = scenario.expectedJoules;
    require(energies.front() == 1000 - expected && energies.back() == 100 + expected && trace.sentJoules == expected,
            std::format("{} wake sent {} J, layers {}/{} J, expected {} J and {}/{} J", scenario.name, trace.sentJoules,
                        energies.front(), energies.back(), expected, 1000 - expected, 100 + expected));
    const bool live = !scenario.acceptedArrivals.empty();
    require(attempt.counts.repetitions != 0 && after->continuation == base->continuation &&
                trace.boundaries.size() == (live ? 1U : 0U),
            "wake cycle must retry and only apply a settlement for a live cause");
    require(evidence.initialDirect == scenario.direct.trial && evidence.initialDelayed == scenario.delayed.trial,
            std::format("{} failed to emit the initial causes", scenario.name));
    require(evidence.accepted == scenario.acceptedArrivals,
            std::format("{} lost or retained a feedback arrival", scenario.name));
    if (live) {
        require(evidence.approved == Positions{scenario.acceptedArrivals.front()},
                std::format("{} must approve once at the first surviving position", scenario.name));
    }
    if (scenario.direct.trial.empty()) {
        require(trace.wakes.empty() && delivered.empty(), "unprompted wake cycle");
    } else {
        const auto first = scenario.direct.trial.front();
        require(!delivered.empty() && delivered.front().coordinate == first &&
                    std::ranges::contains(trace.wakes, std::pair<std::uint64_t, LocalCoordinate>{3, first}),
                "the first trial must reach both sleeping recipients at the initial position");
        if (!live) {
            require(delivered.size() == 1 && trace.wakes.size() == 2,
                    "an echo without a current source woke the recipients again");
        }
    }
}
} // namespace

void checkWakeCycles() {
    const auto cases = cycleCases();
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers{threads};
        for (const auto order : {CompletionOrder::forward, CompletionOrder::reverse, CompletionOrder::unrestricted}) {
            OrderedBatches queue{workers, order};
            for (const auto budget : {1U, 64U}) {
                for (const auto& scenario : cases) {
                    checkCycle(queue, scenario, budget);
                }
            }
            require(queue.largestBatch >= 2, "independent wake causes must run in a common batch");
        }
    }
}
} // namespace derivean::engine::test
