#pragma once
#include "calculation-execution/fn/RouteChanges.hpp"
#include "calculation-execution/schema/ExecutionAttempt.hpp"

namespace derivean::engine::execution::detail {
template <class Continuation>
WorkingState<Continuation> workingCopy(const world::MaterialFields& fields, const Continuation& continuation) {
    WorkingState<Continuation> state{{}, continuation};
    state.points.reserve(fields.extents.size());
    for (std::size_t index = 0; index < fields.extents.size(); ++index) {
        const auto components = world::pointComponents(fields, static_cast<std::uint32_t>(index));
        state.points.push_back({fields.extents[index],
                                {components.begin(), components.end()},
                                fields.internalEnergyJoules[index],
                                fields.momentumKilogramMetersPerSecond[index]});
    }
    return state;
}

template <typename Attempt> Evaluation prepare(Attempt& attempt) {
    const auto& base = **attempt.lease;
    if (!base.matter || !base.matter->fields || attempt.roots.empty() || !attempt.limits.maximumIterations) {
        return reject(attempt.current, "sample requires matter, activations and a positive iteration limit");
    }
    if constexpr (requires { attempt.bindings.validateTime(base.time, attempt.targetTime); }) {
        if (auto result = attempt.bindings.validateTime(base.time, attempt.targetTime); !result) {
            return reject(attempt.current, result.error());
        }
    }
    std::ranges::sort(attempt.roots, {}, [](const auto& entry) {
        return std::tie(entry.group, entry.subgraph, entry.area);
    });
    std::optional<std::uint64_t> identity;
    for (auto& root : attempt.roots) {
        attempt.current = {graph::noIndex, root.area, root.interval, root.group, 1, 1};
        const auto bounds = interval::intervalBounds(root.interval);
        if (!bounds || (identity && *identity != bounds->rootIdentity)) {
            return reject(attempt.current, "missing or unrelated sample interval");
        }
        identity = bounds->rootIdentity;
        if (attempt.groups.empty() || attempt.groups.back().roots.front().group != root.group) {
            attempt.groups.emplace_back();
        }
        attempt.groups.back().roots.push_back(std::move(root));
    }
    attempt.roots.clear();
    for (auto& group : attempt.groups) {
        if (auto result = startPass(group, attempt.bindings, attempt.counts); !result) {
            return result;
        }
        if (!std::ranges::any_of(group.active, std::identity{})) {
            return reject(attempt.current, "group has no active calculation");
        }
    }
    attempt.working.emplace(workingCopy(*base.matter->fields, base.continuation));
    return {};
}
} // namespace derivean::engine::execution::detail
