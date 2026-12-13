#pragma once
#include "calculation-execution/fn/RunBatch.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <limits>

namespace derivean::engine::execution {
template <class Graph, class Time, class Continuation, class Bindings>
[[nodiscard]] auto beginSample(SampleStore<Time, Continuation>& store, std::type_identity_t<Time> targetTime,
                               Bindings bindings, std::vector<Activation> roots, ExecutionLimits limits = {}) {
    return ExecutionAttempt<Graph, Time, Continuation, Bindings>{
        store, store.begin(), std::move(targetTime), std::move(bindings), std::move(roots), limits};
}

template <class Attempt>
[[nodiscard]] std::expected<ExecutionStatus, ExecutionFailure> executeSample(
    Attempt& attempt, WorkQueue& queue, std::size_t workBudget = std::numeric_limits<std::size_t>::max()) {
    if (!attempt.lease) {
        return detail::reject(attempt.current, "sample attempt is closed");
    }
    std::expected<ExecutionStatus, ExecutionFailure> result;
    try {
        result = detail::run(attempt, queue, workBudget);
    } catch (const std::exception& failure) {
        result = detail::reject(attempt.current, failure.what());
    } catch (...) {
        result = detail::reject(attempt.current, "unknown execution failure");
    }
    if (result != ExecutionStatus::paused) {
        attempt.lease.reset();
        attempt.working.reset();
        attempt.groups.clear();
        attempt.work.clear();
    }
    return result;
}
} // namespace derivean::engine::execution
