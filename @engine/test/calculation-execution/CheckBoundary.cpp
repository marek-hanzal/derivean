#include "calculation-acceptance/StockControl.hpp"
#include "calculation-samples/ShortEvent.hpp"
#include <cstdio>
#include <ranges>

namespace derivean::engine::test {
namespace {
using namespace samples;
using namespace simulation::graph;

enum class Proposal { repeated, changed, simultaneous, late, duplicate, refined };

template <Proposal proposal> auto oneChange(const Context& context, const Sample& sample, const Previous& previous) {
    Decision<"cutAtSharedBoundary"> decision{};
    auto& frame = context.value.interval;
    Forward requests;
    Onset positions;
    const auto start = interval::positionIdentity({frame, {0, 1}}).value().coordinate;
    const interval::LocalCoordinate middle{1, 2};
    if (context.value.physicalInterval.durationSeconds == sample.value.physicalInterval.durationSeconds) {
        decision.value = {CalculationAction::split, interval::bindPosition(frame, middle).value()};
    } else if (start <= middle) {
        const bool atOrigin = start == interval::LocalCoordinate{0, 1};
        if (proposal == Proposal::refined && !atOrigin) {
            // Discard the first replay on splitting the right half, then repeat its left child.
            const auto end = interval::positionIdentity({frame, {1, 1}}).value().coordinate;
            if (end == interval::LocalCoordinate{1, 1}) {
                decision.value = {CalculationAction::split, interval::bindPosition(frame, middle).value()};
            } else if (previous.value == 0) {
                decision.value.action = CalculationAction::repeat;
            }
        }
        const auto position =
            interval::bindPosition(frame, atOrigin ? interval::LocalCoordinate{1, 1} : interval::LocalCoordinate{0, 1})
                .value();
        const double impulse = !atOrigin && proposal == Proposal::changed ? 2 : 1;
        if (!atOrigin || proposal != Proposal::late) {
            requests.value.push_back({31, position, lowerArea, upperArea, {{}, impulse}});
        }
        if (!atOrigin && proposal == Proposal::duplicate) {
            requests.value.push_back(requests.value.front());
        }
        positions.value.push_back({upperArea, position});
        if constexpr (proposal == Proposal::simultaneous) {
            requests.value.push_back({32, position, lowerArea, upperArea, {{}, 1}});
            if (atOrigin) {
                requests.value.push_back({31, {frame, {0, 1}}, lowerArea, upperArea, {{}, 1}});
                positions.value.push_back({upperArea, {frame, {0, 1}}});
            }
        }
    }
    return std::tuple{requests, positions, decision, Feedback{1}};
}

inline Settlement settleBoundary(const Stocks& stocks, const Forward& requests) {
    return resolve(stocks, requests.value);
}

Observed approved(const Settlement& result) {
    return {approvedJoules(result, lowerArea)};
}

template <Proposal proposal>
using BoundaryGraph =
    Graph<Source<Context>, Source<Sample>, Source<Stocks>, Source<NoFeedback>,
          Iteration<Previous, NoFeedback, Feedback>, Node<"request", "connected", oneChange<proposal>>,
          Balance<"balance", "connected", settleBoundary, Stocks>, Node<"afterBalance", "connected", approved>,
          Publish<Onset>, Wake<Onset, "contact">, Node<"arrival", "contact", independent>>;

template <Proposal proposal> bool checkEffects() {
    EventStore store(startEvent(firstDay()));
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1).value();
    const auto root = interval::rootInterval(1);
    EventTrace trace;
    WorkQueue queue(2);
    auto attempt = execution::beginSample<BoundaryGraph<proposal>>(
        store, base, prepared, EventBindings{prepared.physical, trace, root}, {{1, "connected", lowerArea, root}});
    const auto result = execution::executeSample(attempt, queue);
    if constexpr (proposal == Proposal::late || proposal == Proposal::changed || proposal == Proposal::duplicate) {
        const auto reason = proposal == Proposal::late      ? "late transfer"
                            : proposal == Proposal::changed ? "conflicting transfer"
                                                            : "duplicate transfer at shared position 31";
        if (!result && result.error().reason.contains(reason) && store.read() == base) {
            return true;
        }
        std::fprintf(stderr, "Boundary 1/2, identity 31 expected %s and rollback, got %s, unchanged revision %d\n",
                     reason, result ? "commit" : result.error().reason.c_str(), store.read() == base);
        return false;
    }
    constexpr double amount = proposal == Proposal::simultaneous ? 3 : 1;
    constexpr std::size_t wakes = proposal == Proposal::simultaneous ? 2 : 1;
    const auto readings = eventEnergies(store.read()->matter);
    const auto expected = std::array{1000 - amount, 100 + amount};
    const auto& accepted = trace.acceptedForecasts;
    constexpr bool refined = proposal == Proposal::refined;
    constexpr std::size_t intervals = refined ? 3 : 2;
    if (!result || trace.sentJoules != amount || readings != expected || accepted.size() != intervals ||
        attempt.counts.repetitions != (refined ? 1 : 0) || attempt.counts.subdivisions != intervals - 1 ||
        accepted.front().second != amount || trace.wakes.size() != wakes ||
        !std::ranges::all_of(accepted | std::views::drop(1), [](const auto& entry) {
            return entry.second == 0;
        })) {
        std::fprintf(stderr,
                     "Boundary 1/2 expected %.1f/%.1f J, %.1f J sent in first of %zu intervals, %zu wakes, %d repeats, "
                     "got %.17g/%.17g J, %.17g J sent, %zu intervals, %zu wakes, %llu repeats (%s)\n",
                     expected[0], expected[1], amount, intervals, wakes, refined, readings[0], readings[1],
                     trace.sentJoules, accepted.size(), trace.wakes.size(),
                     static_cast<unsigned long long>(attempt.counts.repetitions),
                     result ? "committed" : result.error().reason.c_str());
        return false;
    }
    return true;
}

struct BoundaryContacts {
    contacts::ContactBindings bindings;

    auto read(auto input, const contacts::State& state, const execution::Occurrence& occurrence) const {
        return bindings.read(input, state, occurrence);
    }

    auto apply(const auto& field, contacts::State& state, const execution::Occurrence& occurrence) const {
        return bindings.apply(field, state, occurrence);
    }

    std::expected<void, std::string> validate(const contacts::State& before, const contacts::State& after) const {
        const auto& settlement = bindings.approved;
        if (after.continuation != before.continuation + settlement.approved.size() ||
            settlement.balance.before != settlement.balance.after) {
            return std::unexpected("non-conservative boundary transfer");
        }
        return {};
    }
};

enum class Replay { single, late, reordered, changed, duplicateComponent, duplicateIdentity };

template <Replay replay> auto compete(const Stocks& stocks, const Context& context) {
    auto first = contacts::propose<contacts::Case::simultaneous, 0>(stocks, context);
    auto second = contacts::propose<contacts::Case::simultaneous, 2>(stocks, context);
    Decision<"cutAtContact"> decision;
    const auto& frame = context.value.interval;
    const auto begin = interval::positionIdentity({frame, {0, 1}}).value().coordinate;
    const auto end = interval::positionIdentity({frame, {1, 1}}).value().coordinate;
    const interval::LocalCoordinate middle{1, 2};
    if (begin < middle && end > middle) {
        decision.value = {CalculationAction::split, interval::bindPosition(frame, middle).value()};
    } else {
        const auto boundary = interval::bindPosition(frame, end == middle ? interval::LocalCoordinate{1, 1}
                                                                          : interval::LocalCoordinate{0, 1})
                                  .value();
        first.value.front().position = second.value.front().position = boundary;
        if constexpr (replay == Replay::late) {
            if (end == middle) {
                second.value.clear();
            } else {
                first.value.clear();
            }
        } else if constexpr (replay != Replay::single) {
            // The ending and starting intervals name the same two-component parcels in opposite orders.
            auto& components = first.value.front().amount.components;
            components = {{7, 100}, {3, 300}};
            second.value.front().amount.components = {{3, 225}, {7, 75}};
            if (begin == middle) {
                std::ranges::reverse(components);
                std::ranges::reverse(second.value.front().amount.components);
                if constexpr (replay == Replay::changed) {
                    components = {{3, 301}, {7, 99}};
                } else if constexpr (replay == Replay::duplicateComponent) {
                    components = {{3, 300}, {7, 50}, {7, 50}};
                } else if constexpr (replay == Replay::duplicateIdentity) {
                    second.value.push_back(first.value.front());
                }
            }
        }
    }
    return std::tuple{first, second, decision};
}

template <Replay replay> bool checkCompetition() {
    using Competition = Graph<Source<Context>, Source<Stocks>, Node<"propose", "contacts", compete<replay>>,
                              Balance<"distribute", "contacts", contacts::distribute<false>, Stocks>>;
    std::array<world::MaterialVolume, 3> extents{};
    const auto center = simulation::test::separatedLayers().front().extent;
    for (std::size_t area = 0; area < extents.size(); ++area) {
        extents[area] = center;
        for (auto& corner : extents[area].cornersMeters) {
            corner.coordinateX += static_cast<double>(area) - 1;
        }
    }
    simulation::test::ControlPoints input{{center, {{0, 600}}, 6000, {1200, 0, 0}}};
    if constexpr (replay != Replay::single && replay != Replay::late) {
        input.front().components = {{3, 450}, {7, 150}};
    }
    world::MatterView matter;
    simulation::commitMatter(matter, input, simulation::test::controlLayout).value();
    execution::SampleStore<simulation::time::SampleTime, std::size_t> store{{matter, firstDay(), 0}};
    const auto base = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(base->time, 1).value();
    transfer::TransferSettlement settlement;
    WorkQueue queue(1);
    auto attempt = execution::beginSample<Competition>(store, base, prepared, BoundaryContacts{{extents, settlement}},
                                                       {{1, "contacts", 1, interval::rootInterval(1)}});
    const auto result = execution::executeSample(attempt, queue);
    if constexpr (replay == Replay::late || replay == Replay::changed || replay == Replay::duplicateComponent ||
                  replay == Replay::duplicateIdentity) {
        const auto reason = replay == Replay::late                 ? "late transfer"
                            : replay == Replay::changed            ? "conflicting transfer"
                            : replay == Replay::duplicateComponent ? "duplicate component"
                                                                   : "duplicate transfer at shared position 1";
        if (!result && result.error().reason.contains(reason) && store.read() == base) {
            return true;
        }
    } else if (result && store.read()->continuation == 2 && settlement.approved.empty()) {
        const auto& fields = *store.read()->matter->fields;
        const std::vector<world::ComponentMass> expected =
            replay == Replay::single ? std::vector<world::ComponentMass>{{0, 350}, {0, 250}}
                                     : std::vector<world::ComponentMass>{{3, 262.5}, {7, 87.5}, {3, 187.5}, {7, 62.5}};
        if (fields.components == expected && fields.internalEnergyJoules == std::vector<double>{3500, 2500} &&
            fields.momentumKilogramMetersPerSecond == std::vector<world::Vector3Double>{{700, 0, 0}, {500, 0, 0}}) {
            return true;
        }
    }
    const auto& amounts = store.read()->matter->fields->components;
    std::fprintf(stderr, "Shared 600 kg at 1/2, replay=%d, first and last component %.17g and %.17g kg (%s)\n",
                 static_cast<int>(replay), amounts.front().kilograms, amounts.back().kilograms,
                 result ? "committed" : result.error().reason.c_str());
    return false;
}
} // namespace

bool checkBoundary() {
    // At 1/2, offer the same 1 J twice, then change its amount, then add a second identity and an effect at 0.
    return checkEffects<Proposal::repeated>() && checkEffects<Proposal::changed>() &&
           checkEffects<Proposal::simultaneous>() && checkEffects<Proposal::late>() &&
           checkCompetition<Replay::single>() && checkCompetition<Replay::late>() &&
           checkCompetition<Replay::reordered>() && checkCompetition<Replay::changed>() &&
           checkCompetition<Replay::duplicateComponent>() && checkEffects<Proposal::duplicate>() &&
           checkCompetition<Replay::duplicateIdentity>() && checkEffects<Proposal::refined>();
}
} // namespace derivean::engine::test
