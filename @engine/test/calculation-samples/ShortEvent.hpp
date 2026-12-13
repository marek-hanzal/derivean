#pragma once
#include "EventBindings.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include <format>

namespace derivean::engine::test {
namespace samples {
using EventStore = execution::SampleStore<clock::SampleTime, EventContinuation>;

inline EventStore::Sample startEvent(const clock::SampleTime& time, double pulseDurationSeconds = 2) {
    return {eventMatter(), time, {time.elapsedSeconds, forwardWatts * pulseDurationSeconds}};
}

inline clock::SampleTime firstDay() {
    return clock::enterDayTime(clock::deepTimeBoundary(1, 1).value()).value();
}

inline auto beginEvent(EventStore& store, const EventStore::View& current, const clock::PreparedSample& sample,
                       EventTrace& trace, execution::ExecutionLimits limits = {}) {
    const auto root = interval::rootInterval(current->matter->fields->revision);
    const auto& process = current->continuation;
    const bool active =
        process.pendingJoules > 0 || (process.receivedJoules > 0 && process.receivedJoules < process.pulseJoules);
    return execution::beginSample<ShortEventGraph>(
        store, current, sample, EventBindings{sample.physical, trace, root},
        {{1, "lower", lowerArea, root}, {1, "upper", upperArea, root, !active}, {2, "isolated", 3, root}}, limits);
}

inline void requireCommitted(const std::expected<execution::ExecutionStatus, execution::ExecutionFailure>& status) {
    if (!status) {
        const auto& [occurrence, reason] = status.error();
        throw std::runtime_error(std::format("node {} area {} iteration {} failed: {}", occurrence.node,
                                             occurrence.area, occurrence.iteration, reason));
    }
    if (*status != execution::ExecutionStatus::committed) {
        throw std::runtime_error("unexpected work budget exhaustion");
    }
}

inline ShortEventEvidence advanceEvent(EventStore& store, const EventStore::View& before,
                                       const clock::PreparedSample& sample, EventTrace& trace, auto& queue,
                                       bool inspect = false) {
    const auto firstBoundary = trace.boundaries.size();
    const auto firstWake = trace.wakes.size();
    auto attempt = beginEvent(store, before, sample, trace);
    const auto budget = inspect ? 2 : std::numeric_limits<std::size_t>::max();
    auto status = execution::executeSample(attempt, queue, budget);
    while (status == execution::ExecutionStatus::paused) {
        const auto visible = store.read();
        if (visible != before ||
            world::readSection(visible->matter, simulation::test::frontSection(1, 0.5)).value().fields !=
                before->matter->fields ||
            eventEnergies(visible->matter) != eventEnergies(before->matter)) {
            throw std::runtime_error("partial event visible during interval refinement");
        }
        status = execution::executeSample(attempt, queue, budget);
    }
    requireCommitted(status);
    const auto after = store.read();
    if (after != attempt.published || after->matter->fields == before->matter->fields ||
        after->matter->fields->revision != before->matter->fields->revision + 1 || after->time != sample.after) {
        throw std::runtime_error("event did not publish exactly one new revision and its physical time");
    }
    ShortEventEvidence evidence{before->matter,
                                after->matter,
                                {trace.boundaries.begin() + firstBoundary, trace.boundaries.end()},
                                {},
                                attempt.counts.acceptedIntervals,
                                attempt.counts.repetitions};
    for (const auto& [area, position] : std::span(trace.wakes).subspan(firstWake)) {
        if ((area == lowerArea || area == upperArea) && !std::ranges::contains(evidence.wakePositions, position)) {
            evidence.wakePositions.push_back(position);
        }
    }
    return evidence;
}
} // namespace samples

[[nodiscard]] inline ShortEventEvidence runShortEvent() {
    samples::EventStore store{samples::startEvent(samples::firstDay())};
    WorkQueue queue{2};
    samples::EventTrace trace;
    const auto before = store.read();
    return samples::advanceEvent(store, before, samples::clock::prepareDayTimeSample(before->time, 10).value(), trace,
                                 queue);
}
} // namespace derivean::engine::test
