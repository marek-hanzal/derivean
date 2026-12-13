#include "CompletionOrder.hpp"
#include "Expect.hpp"
#include "QuarterSecondReference.hpp"
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test {
namespace {
using namespace samples;
using simulation::interval::LocalCoordinate;

void checkBoundaries(const EventTrace& trace, bool shortened) {
    const auto reference = quarterSecondReference(shortened);
    const auto& boundaries = trace.boundaries;
    const auto expected = shortened ? std::vector{3.0, 3.5, 10.0} : std::vector{3.0, 4.0, 5.0, 7.0, 10.0};
    for (const auto seconds : expected) {
        require(std::ranges::count(boundaries, seconds, &EventBoundary::seconds) == 1,
                std::format("expected one accepted interval ending at {} s", seconds));
    }
    double previous = 0;
    for (const auto& row : boundaries) {
        require(row.seconds > previous && row.seconds <= 10, "unordered or invalid boundary");
        const auto tick = static_cast<std::size_t>(4 * row.seconds);
        require(row.seconds * 4 == tick, "non-reference tick");
        const auto& target = reference.at(tick);
        const auto at = std::format(" at {} s", row.seconds);
        compare(row.lowerJoules, target.lowerJoules(), "A J" + at);
        compare(row.upperJoules, target.upperJoules(), "B J" + at);
        compare(row.lowerJoules + row.upperJoules, 1100, "total J" + at);
        compare(row.sentJoules, target.sentHalfJoules / 2.0, "A to B J" + at);
        compare(row.returnedJoules, target.returnedHalfJoules / 2.0, "B to A J" + at);
        compare(row.pendingJoules, target.remainingReturnTicks / 2.0, "remaining J" + at);
        previous = row.seconds;
    }
}

void checkRepair(const EventTrace& trace) {
    require(trace.independentPasses.size() == 1 &&
                !interval::intervalBounds(trace.independentPasses.front().interval).value().parent,
            "independent branch must evaluate the root exactly once");
    require(!trace.receiverCuts.empty(), "receiver did not refine the transmitting branch");
    for (const auto& occurrence : trace.receivers) {
        const auto start = interval::positionIdentity({occurrence.interval, {0, 1}}).value().coordinate;
        require(start >= LocalCoordinate{3, 10}, "sleeping receiver evaluated before onset");
    }
    require(std::ranges::contains(trace.wakes, std::pair{upperArea, LocalCoordinate{3, 10}}) &&
                std::ranges::contains(trace.wakes, std::pair{lowerArea, LocalCoordinate{4, 10}}),
            "missing wake at 3/10 or feedback at 4/10");
    const auto provisional = std::ranges::find_if(trace.forecasts, [](const auto& trial) {
        return trial.second == 980;
    });
    require(provisional != trace.forecasts.end() && std::ranges::contains(trace.alerts, 980.0),
            "provisional downstream energy did not activate its dependent branch");
    const auto& trial = provisional->first;
    const auto corrected = [&](const auto& entry) {
        const auto& occurrence = entry.first;
        return occurrence.interval == trial.interval && occurrence.iteration > trial.iteration &&
               occurrence.generation > trial.generation && entry.second == 986;
    };
    const auto replacement = std::ranges::find_if(trace.forecasts, corrected);
    require(replacement != trace.forecasts.end() &&
                trace.horizons.at(provisional - trace.forecasts.begin()) == LocalCoordinate{7, 10} &&
                trace.horizons.at(replacement - trace.forecasts.begin()) == LocalCoordinate{7, 10},
            "correction must replace the 7/10 prediction on the same interval");
    require(std::ranges::count_if(trace.acceptedForecasts, corrected) == 1 &&
                std::ranges::none_of(trace.acceptedForecasts,
                                     [](const auto& entry) {
                                         return entry.second == 980;
                                     }),
            "trial value applied or corrected downstream value lost");
}

auto replay(auto& queue, bool inspect, bool shortened) {
    EventStore store{startEvent(firstDay(), shortened ? 0.5 : 2)};
    const auto initial = store.read();
    EventTrace trace;
    const auto evidence = advanceEvent(
        store, initial, simulation::time::prepareDayTimeSample(initial->time, 10).value(), trace, queue, inspect);
    checkBoundaries(trace, shortened);
    if (!shortened) {
        checkRepair(trace);
    } else {
        require(evidence.wakePositions == std::vector{LocalCoordinate{3, 10}} && trace.returnedJoules == 0,
                "short pulse incorrectly initiated a return");
    }
    const auto committed = store.read();
    const auto energies = eventEnergies(committed->matter);
    compare(energies.front(), trace.boundaries.back().lowerJoules, "committed A J");
    compare(energies.back(), trace.boundaries.back().upperJoules, "committed B J");
    compare(committed->continuation.alertJoules, 0, "discarded downstream J");
    compare(committed->continuation.independentIntegralJoules, 10, "independent integral J");
    require(eventEnergies(initial->matter) == std::array{1000.0, 100.0}, "original view mutated");
    EventTrace next;
    advanceEvent(store, committed, simulation::time::prepareDayTimeSample(committed->time, 1).value(), next, queue,
                 inspect);
    const auto following = store.read();
    require(eventEnergies(following->matter) == energies && next.receivers.empty() && next.wakes.empty(),
            "a stale transfer or wake survived into the next sample");
    compare(following->continuation.independentIntegralJoules, 11, "following integral J");
    compare(following->continuation.alertJoules, 0, "following alert J");
    return std::array{committed, following};
}

// An additional replay exposes each exact 1/40 boundary as a separate sample. The reference itself never
// calls the graph. Binary quarter seconds and half-joules permit exact comparisons throughout this control.
void checkQuarterSeconds(WorkQueue& queue, bool shortened, const EventStore::View& whole) {
    EventStore store{startEvent(firstDay(), shortened ? 0.5 : 2)};
    const auto reference = quarterSecondReference(shortened);
    EventTrace trace;
    for (std::size_t tick = 1; tick < reference.size(); ++tick) {
        const auto base = store.read();
        const auto prepared = simulation::time::prepareDayTimeSample(base->time, {1, 4}).value();
        const auto event = advanceEvent(store, base, prepared, trace, queue);
        const auto energies = eventEnergies(event.after);
        const auto& expected = reference[tick];
        const auto label = std::format(" at {}/40", tick);
        compare(energies[0], expected.lowerJoules(), "A J" + label);
        compare(energies[1], expected.upperJoules(), "B J" + label);
        compare(store.read()->continuation.pendingJoules, expected.remainingReturnTicks / 2.0, "return J" + label);
        require(event.boundaries.size() == 1 && event.boundaries.front().seconds == tick / 4.0,
                "sample evidence contained a boundary of a previous revision");
    }
    const auto final = store.read();
    require(final->time == whole->time && final->continuation == whole->continuation &&
                final->matter->fields->internalEnergyJoules == whole->matter->fields->internalEnergyJoules,
            "forty commitments differ from a single uninterrupted sample");
}

void checkTransition() {
    // At N = 144155116800000000 / 4 the final Deep Time interval is exactly 4 seconds.
    constexpr auto count = 36'038'779'200'000'000ULL;
    WorkQueue queue{2};
    const auto initialTime = simulation::time::deepTimeBoundary(count - 1, count).value();
    EventStore store{startEvent(initialTime)};
    const auto initial = store.read();
    EventTrace trace;
    advanceEvent(store, initial, simulation::time::prepareDeepTimeSample(initialTime).value(), trace, queue);
    const auto boundary = store.read();
    require(boundary->time.step == count && eventEnergies(boundary->matter) == std::array{990.0, 110.0} &&
                boundary->continuation.receivedJoules == 10 && boundary->continuation.pendingJoules == 6,
            "return must start at the last Deep Time boundary");
    const auto day = simulation::time::enterDayTime(boundary->time).value();
    store.replace({boundary->matter, day, boundary->continuation});
    const auto dayStart = store.read();
    advanceEvent(store, dayStart, simulation::time::prepareDayTimeSample(day, 6).value(), trace, queue);
    checkBoundaries(trace, false);
    const auto final = store.read();
    const auto uninterrupted = replay(queue, false, false).front();
    auto expected = uninterrupted->continuation;
    expected.originSeconds = initialTime.elapsedSeconds;
    require(eventEnergies(final->matter) == eventEnergies(uninterrupted->matter) && final->continuation == expected &&
                final->time.elapsedSeconds == day.elapsedSeconds + 6,
            "transition changed the result");
    // S09a can resume from just the accepted data, including at the end of the first Day Time second.
    EventStore restored{*dayStart};
    EventTrace continued;
    advanceEvent(restored, restored.read(), simulation::time::prepareDayTimeSample(day, 1).value(), continued, queue);
    const auto fifth = restored.read();
    require(eventEnergies(fifth->matter) == std::array{982.0, 118.0} && fifth->continuation.pendingJoules == 4,
            "expected 4 J pending at 5 s");
    for (bool clearReturn : {false, true}) {
        auto copied = *fifth;
        if (clearReturn) {
            copied.continuation.pendingJoules = 0;
        }
        EventStore resumed{copied};
        EventTrace resumedTrace;
        advanceEvent(resumed, resumed.read(), simulation::time::prepareDayTimeSample(copied.time, 5).value(),
                     resumedTrace, queue);
        const auto after = resumed.read();
        require(eventEnergies(after->matter) == eventEnergies(clearReturn ? fifth->matter : final->matter),
                "identical matter with different pending return evolved incorrectly");
        if (!clearReturn) {
            require(after->time == final->time && after->continuation == final->continuation,
                    "restored continuation diverged");
        }
    }
}
} // namespace

void checkShortEvents() {
    WorkQueue serial;
    const auto baseline = replay(serial, false, false);
    const auto section = runShortEvent();
    compareMatter(*section.after->fields, *baseline.front()->matter->fields);
    require(section.before->fields != section.after->fields &&
                section.acceptedIntervals == section.boundaries.size() + 1 && section.repetitions > 0 &&
                section.wakePositions == std::vector{LocalCoordinate{3, 10}, LocalCoordinate{4, 10}},
            "section evidence differs from the accepted event");
    checkQuarterSeconds(serial, false, baseline.front());
    const auto shortened = replay(serial, false, true);
    checkQuarterSeconds(serial, true, shortened.front());
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers{threads};
        for (const auto order : {CompletionOrder::forward, CompletionOrder::reverse, CompletionOrder::unrestricted}) {
            OrderedBatches queue{workers, order};
            for (const bool inspect : {false, true}) {
                const auto actual = replay(queue, inspect, false);
                for (std::size_t step = 0; step < baseline.size(); ++step) {
                    compareMatter(*actual[step]->matter->fields, *baseline[step]->matter->fields);
                    require(actual[step]->time == baseline[step]->time &&
                                actual[step]->continuation == baseline[step]->continuation,
                            "replay continuation or time");
                }
            }
        }
    }
    checkTransition();
}
} // namespace derivean::engine::test
