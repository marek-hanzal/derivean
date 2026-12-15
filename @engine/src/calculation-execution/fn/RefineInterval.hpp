#pragma once
#include "calculation-execution/fn/InvalidateFeedback.hpp"
#include "calculation-execution/fn/OwnBoundary.hpp"
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/schema/ExecutionLimits.hpp"
#include "interval-execution/fn/SplitInterval.hpp"
#include <iterator>

namespace derivean::engine::execution::detail {
template <class Graph>
Evaluation decide(ExecutionGroup<Graph>& group, const Occurrence& occurrence,
                  const graph::CalculationDecision& decision) {
    using Action = graph::CalculationAction;
    switch (decision.action) {
    case Action::accept:
        return {};
    case Action::reject:
        return reject(occurrence, decision.reason.empty() ? "rejected by calculation" : decision.reason);
    case Action::repeat:
        group.repeat = occurrence.node;
        return {};
    case Action::sleep:
        if (!decision.position) {
            return {};
        }
        break;
    case Action::split:
        break;
    default:
        return reject(occurrence, "invalid calculation action");
    }
    if (!decision.position) {
        return reject(occurrence, "subdivision requires an interior position");
    }
    const auto local = interval::transferPosition(*decision.position, occurrence.interval);
    if (!local || local->coordinate == interval::LocalCoordinate{0, 1}) {
        return reject(occurrence, "invalid or non-advancing interval boundary");
    }
    if (local->coordinate == interval::LocalCoordinate{1, 1}) {
        if (decision.action == Action::sleep) {
            return {};
        }
        return reject(occurrence, "subdivision does not shorten interval");
    }
    if (!group.cut || *interval::positionIdentity(*local) < *interval::positionIdentity(group.cut->position)) {
        group.cut = Subdivision{*local, occurrence.node};
    }
    return {};
}

template <class Graph> Evaluation inspect(ExecutionGroup<Graph>& group, std::size_t node, const auto& bindings) {
    const auto& occurrence = group.occurrences[node];
    if (!group.errors[node].empty()) {
        return reject(occurrence, group.errors[node]);
    }
    Evaluation outcome;
    dispatch<Graph>(node, [&]<std::size_t index>() {
        visitOutputs<Graph, index>(group.results, [&](std::uint32_t field, auto& output) {
            if constexpr (requires { bindings.observe(std::as_const(output), occurrence); }) {
                bindings.observe(std::as_const(output), occurrence);
            }
            if (!outcome) {
                return;
            }
            using Value = decltype(output.value);
            if constexpr (std::same_as<Value, std::vector<simulation::transfer::TransferRequest>>) {
                outcome = ownRequests(group, occurrence, field, output.value);
            } else if constexpr (std::same_as<Value, graph::CalculationDecision>) {
                outcome = decide(group, occurrence, output.value);
            } else if constexpr (std::same_as<Value, graph::ChangeLocation>) {
                outcome = emitChange(group, occurrence, field, output.value);
            } else if constexpr (std::same_as<Value, std::vector<graph::ChangeLocation>>) {
                for (const auto& change : output.value) {
                    outcome = emitChange(group, occurrence, field, change);
                    if (!outcome) {
                        break;
                    }
                }
            }
        });
    });
    return outcome;
}

template <class Graph> void resetInterval(ExecutionGroup<Graph>& group) {
    group.iteration = 1;
    group.previousDeliveries.clear();
    group.feedbackSources.clear();
    group.previous = {};
    group.previouslyComplete.fill(false);
    group.accepted = false;
}

template <class Graph>
Evaluation split(ExecutionGroup<Graph>& group, const ExecutionLimits& limits, const auto& bindings,
                 ExecutionCounts& counts) {
    const auto& occurrence = group.occurrences[group.cut->requester];
    if (counts.subdivisions >= limits.maximumSubdivisions) {
        return reject(occurrence, "sample subdivision limit exhausted");
    }
    bool replacing = false;
    if constexpr (requires { bindings.replacesPendingCut(*group.cut); }) {
        replacing = bindings.replacesPendingCut(*group.cut);
    }
    if (replacing && group.pending.empty()) {
        return reject(occurrence, "missing pending interval for replacement");
    }
    auto right = group.roots;
    for (std::size_t index = 0; index < right.size(); ++index) {
        auto& root = group.roots[index];
        const auto sibling = replacing ? group.pending.back().at(index).interval : interval::Interval{};
        auto children = interval::splitInterval(root.interval, group.cut->position, sibling);
        if (!children) {
            return reject(occurrence, children.error());
        }
        root.interval = std::move(children->first);
        right[index].interval = std::move(children->second);
    }
    ++counts.subdivisions;
    if (replacing) {
        group.pending.back() = std::move(right);
    } else {
        group.pending.push_back(std::move(right));
    }
    resetInterval(group);
    return startPass(group, bindings, counts);
}

template <class Graph>
Evaluation finishPass(ExecutionGroup<Graph>& group, const ExecutionLimits& limits, const auto& bindings,
                      ExecutionCounts& counts) {
    // Removing a previous wake invalidates its recipient even if no replacement was emitted.
    for (const auto& delivery : group.incoming) {
        if (std::ranges::find(group.outgoing, delivery) == group.outgoing.end()) {
            // The sender may no longer be bound. Report the affected calculation in the current pass.
            group.repeat = activeRecipient(group, delivery);
            break;
        }
    }
    group.previouslyComplete = group.complete;
    invalidateFeedback(group);
    if (!group.repeat) {
        group.accepted = true;
        return {};
    }
    if (group.iteration >= limits.maximumIterations) {
        return reject(group.occurrences[*group.repeat], "feedback limit exhausted without convergence");
    }
    ++counts.repetitions;
    ++group.iteration;
    group.previous = std::move(group.results);
    if (std::ranges::any_of(group.outgoing, &Delivery::feedback)) {
        group.previousDeliveries = std::move(group.outgoing);
        group.feedbackSources.assign(std::make_move_iterator(group.occurrences.begin()),
                                     std::make_move_iterator(group.occurrences.end()));
    } else {
        group.previousDeliveries.clear();
        group.feedbackSources.clear();
    }
    return startPass(group, bindings, counts);
}
} // namespace derivean::engine::execution::detail
