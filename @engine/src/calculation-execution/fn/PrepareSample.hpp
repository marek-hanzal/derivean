#pragma once
#include "calculation-execution/fn/OwnBoundary.hpp"
#include "calculation-execution/fn/ValidateActivation.hpp"
#include "calculation-execution/schema/ExecutionAttempt.hpp"
#include "matter-field/fn/MaterialField.hpp"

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

template <typename Attempt> Evaluation prepare(Attempt& attempt, const auto& base) {
    if (attempt.roots.empty() || !attempt.limits.maximumIterations) {
        return reject(attempt.current, "sample requires activations and a positive iteration limit");
    }
    if (base && (!base->matter || !base->matter->fields)) {
        return reject(attempt.current, "invalid sample inventory");
    }
    if constexpr (!Attempt::initializing && !Attempt::preservesSpatialFields) {
        if (base && world::hasMaterialFieldGradients(*base->matter->fields)) {
            return reject(attempt.current, "S03 execution cannot evolve matter with spatial gradients");
        }
    }
    if constexpr (Attempt::preservesSpatialFields) {
        if (auto valid = std::as_const(attempt.bindings).validateBase(base->matter); !valid) {
            return reject(attempt.current, valid.error());
        }
    }
    if constexpr (requires { std::as_const(attempt.bindings).validateTime(base->time, attempt.targetTime); }) {
        static_assert(!Attempt::initializing, "initialization has no time transition");
        if (auto valid = std::as_const(attempt.bindings).validateTime(base->time, attempt.targetTime); !valid) {
            return reject(attempt.current, valid.error());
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
        if (!claimArea(attempt.areaOwners, root.area, root.group)) {
            return reject(attempt.current, "overlapping areas require a common group");
        }
        identity = bounds->rootIdentity;
        if (attempt.groups.empty() || attempt.groups.back().roots.front().group != root.group) {
            attempt.groups.emplace_back();
        }
        attempt.groups.back().roots.push_back(std::move(root));
    }
    attempt.roots.clear();
    for (auto& group : attempt.groups) {
        const auto& root = group.roots.front();
        attempt.current = {graph::noIndex, root.area, root.interval, root.group, group.iteration, group.generation + 1};
        if (auto result = startPass(group, attempt.bindings, attempt.counts); !result) {
            return result;
        }
        if (!std::ranges::any_of(group.active, std::identity{})) {
            return reject(attempt.current, "group has no active calculation");
        }
        if (auto result = validateActivation(group); !result) {
            return result;
        }
    }
    attempt.lease = attempt.store.begin(base);
    if (!attempt.lease) {
        return reject(attempt.current, "superseded sample or session");
    }
    return {};
}
} // namespace derivean::engine::execution::detail
