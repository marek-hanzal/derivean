#pragma once
#include "calculation-execution/fn/AcceptIntervals.hpp"
#include "calculation-execution/fn/EvaluateNode.hpp"
#include "calculation-execution/fn/PrepareSample.hpp"
#include <cstdint>

namespace derivean::engine::execution::detail {
// Finish a complete ready set before interpreting any output. Pausing mid-batch retains the same indexed slots.
template <class Attempt> Evaluation collect(Attempt& attempt) {
    for (const auto& task : attempt.work) {
        auto& group = attempt.groups[task.group];
        group.complete[task.node] = true;
        attempt.current = group.occurrences[task.node];
        if (auto result = inspect(group, task.node, attempt.bindings); !result) {
            return result;
        }
    }
    attempt.work.clear();
    attempt.next = 0;
    for (auto& group : attempt.groups) {
        if (group.accepted) {
            continue;
        }
        if constexpr (Attempt::preservesSpatialFields) {
            auto repaired = attempt.bindings.repair(std::as_const(group), (**attempt.lease).matter,
                                                    attempt.working->matter, attempt.counts);
            if (!repaired) {
                return std::unexpected(repaired.error());
            }
            if (*repaired) {
                resetInterval(group);
                if (auto result = startPass(group, attempt.bindings, attempt.counts); !result) {
                    return result;
                }
                continue;
            }
        }
        auto result = group.cut ? split(group, attempt.limits, attempt.bindings, attempt.counts)
                                : routeChanges(group, attempt.bindings, attempt.counts);
        if (!result) {
            return result;
        }
    }
    return {};
}

template <class Attempt> Evaluation schedule(Attempt& attempt) {
    bool allAccepted = true;
    for (std::size_t index = 0; index < attempt.groups.size(); ++index) {
        auto& group = attempt.groups[index];
        if (group.accepted) {
            continue;
        }
        if constexpr (Attempt::preservesSpatialFields) {
            attempt.bindings.setPendingIntervals(group.pending.size());
        }
        const auto start = attempt.work.size();
        for (std::size_t node = 0; node < group.size; ++node) {
            if (ready(group, node)) {
                attempt.work.push_back({index, node});
            }
        }
        if (start == attempt.work.size()) {
            for (std::size_t node = 0; node < group.size; ++node) {
                if (group.active[node] && !group.complete[node]) {
                    return reject(group.occurrences[node], "missing active producer for a required input");
                }
            }
            if (auto result = finishPass(group, attempt.limits, attempt.bindings, attempt.counts); !result) {
                return result;
            }
        }
        allAccepted &= group.accepted;
    }
    if (allAccepted) {
        for (const auto& group : attempt.groups) {
            if (auto result = validateBalances(group); !result) {
                return result;
            }
        }
        return acceptIntervals(attempt);
    }
    return {};
}

template <class Attempt>
std::expected<ExecutionStatus, ExecutionFailure> run(Attempt& attempt, auto& queue, std::size_t budget) {
    if (!attempt.store.isActive(attempt.lease)) {
        return reject(attempt.current, "superseded sample or session");
    }
    if (!attempt.working) {
        if constexpr (Attempt::initializing) {
            attempt.working.emplace();
        } else if constexpr (Attempt::preservesSpatialFields) {
            const auto& base = **attempt.lease;
            attempt.working.emplace(typename decltype(attempt.working)::value_type{{}, base.continuation, base.matter});
        } else {
            const auto& base = **attempt.lease;
            attempt.working.emplace(workingCopy(*base.matter->fields, base.continuation, base.matter));
        }
    }
    while (!attempt.groups.empty()) {
        if (attempt.work.empty()) {
            if (auto result = schedule(attempt); !result) {
                return std::unexpected(result.error());
            }
            if (attempt.work.empty()) {
                continue;
            }
        }
        if (budget == 0) {
            return ExecutionStatus::paused;
        }
        // Use the first pending occurrence for failures raised by the queue before collection.
        const auto& first = attempt.work[attempt.next];
        attempt.current = attempt.groups[first.group].occurrences[first.node];
        if (!attempt.store.isActive(attempt.lease)) {
            return reject(attempt.current, "superseded sample or session");
        }
        auto count = std::min(budget, attempt.work.size() - attempt.next);
        if constexpr (Attempt::preservesSpatialFields) {
            count = static_cast<std::size_t>(std::min<std::uint64_t>(
                count, std::as_const(attempt.bindings).evaluationsRemaining(std::as_const(attempt.counts))));
            if (!count) {
                return reject(attempt.current, "sample refinement evaluation limit exhausted");
            }
        }
        queue.runBatch(count, [&](std::size_t index) {
            const auto& task = attempt.work[attempt.next + index];
            evaluateNode(attempt.groups[task.group], task.node, attempt.bindings, *attempt.working);
        });
        ++attempt.counts.batches;
        attempt.counts.evaluations += count;
        if (!attempt.store.isActive(attempt.lease)) {
            return reject(attempt.current, "superseded sample or session");
        }
        budget -= count;
        attempt.next += count;
        if (attempt.next == attempt.work.size()) {
            if (auto result = collect(attempt); !result) {
                return std::unexpected(result.error());
            }
        }
    }
    if (auto result = publish(attempt); !result) {
        return std::unexpected(result.error());
    }
    return ExecutionStatus::committed;
}
} // namespace derivean::engine::execution::detail
