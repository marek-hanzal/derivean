#pragma once
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

namespace derivean::engine::execution {
// One dimensionless frame for the feedback loop. It has no physical duration and cannot be subdivided.
// A previous sample participates only in stale-work checks and revision numbering.
template <class Graph, class Continuation, class Bindings>
[[nodiscard]] auto beginInitialization(
    SampleStore<simulation::time::SampleTime, Continuation>& store,
    const typename SampleStore<simulation::time::SampleTime, Continuation>::View& base, std::uint64_t deepTimeStepCount,
    Bindings bindings, std::uint64_t maximumIterations) {
    using Time = simulation::time::SampleTime;
    const auto origin = simulation::time::deepTimeBoundary(0, deepTimeStepCount);
    ExecutionAttempt<Graph, Time, Continuation, Bindings, true> attempt{
        store,
        {},
        origin.value_or(Time{}),
        std::move(bindings),
        {{1, "", 0, simulation::interval::rootInterval(0)}},
        {maximumIterations, 0}};
    if (!origin) {
        attempt.invalid = ExecutionFailure{attempt.current, "invalid initial Deep Time step count"};
    } else if (auto result = detail::prepare(attempt, base); !result) {
        attempt.invalid = result.error();
    }
    return attempt;
}
} // namespace derivean::engine::execution
