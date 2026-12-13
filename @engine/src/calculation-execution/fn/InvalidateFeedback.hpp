#pragma once
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include <algorithm>

namespace derivean::engine::execution::detail {
// Follow data and wake paths across both passes. A withdrawn route still identifies
// the previous cycle, whose own correction must survive into the next iteration.
template <class Graph> auto dependents(const ExecutionGroup<Graph>& group, std::string_view recipient) {
    constexpr auto& plan = Graph::plan;
    std::array<bool, ExecutionGroup<Graph>::size> affected{};
    bool changed = false;
    const auto include = [&](std::size_t node) {
        if (!affected[node]) {
            affected[node] = true;
            changed = true;
        }
    };
    const auto wake = [&](std::string_view subgraph) {
        for (std::size_t node = 0; node < group.size; ++node) {
            if (plan.nodes[node].subgraph == subgraph) {
                include(node);
            }
        }
    };
    wake(recipient);
    while (changed) {
        changed = false;
        for (const auto& input : plan.inputs) {
            const auto follow = [&](std::size_t field) {
                const auto producer = plan.fields[field].producer;
                if (producer != graph::noIndex && affected[producer]) {
                    include(input.node);
                }
            };
            if (plan.fields[input.field].origin == graph::Origin::previous) {
                const auto& edge = *std::ranges::find(plan.iterations, input.field, &graph::PlannedIteration::previous);
                follow(edge.initial);
                follow(edge.next);
            } else {
                follow(input.field);
            }
        }
        for (const auto* routes : {&group.previousDeliveries, &group.incoming, &group.outgoing}) {
            for (const auto& route : *routes) {
                if (affected[route.source]) {
                    wake(route.recipient);
                }
            }
        }
    }
    return affected;
}

template <class Graph> void invalidateFeedback(ExecutionGroup<Graph>& group) {
    if (!std::ranges::any_of(group.incoming, &Delivery::feedback)) {
        return;
    }
    std::array<bool, ExecutionGroup<Graph>::size> stale{};
    const auto changedInputs = [&](const auto& before, const auto& after) {
        for (const auto& route : before) {
            if (std::ranges::find(after, route) != after.end()) {
                continue;
            }
            const auto affected = dependents(group, route.recipient);
            if (affected[route.source]) {
                // A reaction inside the same loop must be able to converge by iteration.
                continue;
            }
            for (std::size_t node = 0; node < group.size; ++node) {
                stale[node] |= affected[node];
            }
        }
    };
    changedInputs(group.previousDeliveries, group.outgoing);
    changedInputs(group.outgoing, group.previousDeliveries);
    for (const auto& input : group.incoming) {
        if (input.feedback && stale[input.source] && group.complete[input.source]) {
            group.repeat = input.source;
            break;
        }
    }
    if (group.repeat) {
        // Keep independent causes, including late arrivals. Recompute the dependent reactions
        // and iteration values from the same interval start without seeding them from a stale loop.
        std::erase_if(group.outgoing, [&](const auto& route) {
            return route.feedback && stale[route.source];
        });
        for (std::size_t node = 0; node < group.size; ++node) {
            if (stale[node]) {
                group.previouslyComplete[node] = false;
            }
        }
    }
}
} // namespace derivean::engine::execution::detail
