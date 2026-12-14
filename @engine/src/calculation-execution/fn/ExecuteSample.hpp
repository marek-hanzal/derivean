#pragma once
#include "calculation-execution/fn/RunBatch.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <limits>

namespace derivean::engine::execution {
// A stale request or an invalid plan must not revoke a valid paused attempt.
// The time owner checks the whole proposed transition against the retained base.
template <class Graph, class Time, class Continuation, class Prepared, class Bindings>
[[nodiscard]] auto beginSample(SampleStore<Time, Continuation>& store,
                               const typename SampleStore<Time, Continuation>::View& base, const Prepared& prepared,
                               Bindings bindings, std::vector<Activation> roots, ExecutionLimits limits = {}) {
    ExecutionAttempt<Graph, Time, Continuation, Bindings> attempt{
        store, {}, prepared.after, std::move(bindings), std::move(roots), limits};
    if (!base || !validatePreparedSample(base->time, prepared)) {
        attempt.invalid = ExecutionFailure{attempt.current, "invalid sample time transition"};
        return attempt;
    }
    if constexpr (decltype(attempt)::preservesSpatialFields) {
        auto frame = std::as_const(attempt.bindings).validateFrame(prepared.physical, std::as_const(attempt.roots));
        if (!frame) {
            attempt.invalid = ExecutionFailure{attempt.current, frame.error()};
            return attempt;
        }
    }
    if (auto result = detail::prepare(attempt, base); !result) {
        attempt.invalid = result.error();
    }
    return attempt;
}

template <class Attempt>
[[nodiscard]] std::expected<ExecutionStatus, ExecutionFailure> executeSample(
    Attempt& attempt, auto& queue, std::size_t workBudget = std::numeric_limits<std::size_t>::max()) {
    if (attempt.invalid) {
        return std::unexpected(*attempt.invalid);
    }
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
        attempt.areaOwners.clear();
        attempt.work.clear();
    }
    return result;
}
} // namespace derivean::engine::execution
