#pragma once
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "calculation-execution/schema/SampleSequence.hpp"

namespace derivean::engine::execution {
template <class View, class Factory>
[[nodiscard]] auto beginSequence(View base, std::uint64_t count, Factory makeAttempt) {
    return SampleSequence<View, Factory>{std::move(base), count, std::move(makeAttempt)};
}

// The caller decides the target and supplies the next physical context. Carry the exact published handle
// to the next step so a concurrent world replacement can never redirect this request into another run.
template <class View, class Factory>
[[nodiscard]] std::expected<ExecutionStatus, ExecutionFailure> executeSequence(
    SampleSequence<View, Factory>& sequence, auto& queue,
    std::size_t workBudget = std::numeric_limits<std::size_t>::max()) {
    const Occurrence request{simulation::graph::noIndex, 0, {}, 0, 0, 0};
    if (!sequence.current || sequence.failed) {
        return detail::reject(request, "missing base or rejected sequence");
    }
    while (sequence.remaining > 0) {
        if (!workBudget) {
            return ExecutionStatus::paused;
        }
        if (!sequence.active) {
            try {
                sequence.active.emplace(sequence.makeAttempt(std::as_const(sequence.current)));
            } catch (const std::exception& failure) {
                sequence.failed = true;
                return detail::reject(request, failure.what());
            }
        }
        auto& attempt = *sequence.active;
        if (attempt.lease && *attempt.lease != sequence.current) {
            sequence.failed = true;
            sequence.active.reset();
            return detail::reject(request, "sample does not start on the preceding revision");
        }
        const auto before = attempt.counts.evaluations;
        const auto result = executeSample(attempt, queue, workBudget);
        if (!result) {
            sequence.failed = true;
            sequence.active.reset();
            return result;
        }
        if (*result == ExecutionStatus::paused) {
            return result;
        }
        workBudget -= attempt.counts.evaluations - before;
        sequence.current = std::move(attempt.published);
        sequence.active.reset();
        --sequence.remaining;
    }
    return ExecutionStatus::committed;
}
} // namespace derivean::engine::execution
