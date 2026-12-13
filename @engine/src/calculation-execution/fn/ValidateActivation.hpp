#pragma once
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/fn/RouteChanges.hpp"

namespace derivean::engine::execution::detail {
// Before taking the lease, allow every wake that a reachable calculation could emit. The plan's inputs
// are in topological order, so one scan removes all dependents of unavailable first-pass producers.
template <class Graph> Evaluation validateActivation(const ExecutionGroup<Graph>& group) {
    constexpr const auto& plan = Graph::plan;
    auto possible = group.active;
    if (std::ranges::all_of(possible, std::identity{})) {
        return {};
    }
    for (;;) {
        auto reachable = possible;
        const graph::PlannedInput* blocked = nullptr;
        for (const auto& input : plan.inputs) {
            auto field = input.field;
            if (plan.fields[field].origin == graph::Origin::previous) {
                field = std::ranges::find(plan.iterations, field, &graph::PlannedIteration::previous)->initial;
            }
            const auto producer = plan.fields[field].producer;
            if (producer != graph::noIndex && !reachable[producer]) {
                reachable[input.node] = false;
                if (group.active[input.node] && !blocked) {
                    blocked = &input;
                }
            }
        }
        if (!blocked) {
            return {};
        }
        bool expanded = false;
        for (const auto& wake : plan.wakes) {
            if (!reachable[plan.fields[wake.change].producer]) {
                continue;
            }
            for (std::size_t node = 0; node < group.size; ++node) {
                if (!possible[node] && plan.nodes[node].subgraph == wake.recipient) {
                    possible[node] = true;
                    expanded = true;
                }
            }
        }
        if (!expanded) {
            return reject(group.occurrences[blocked->node],
                          "unreachable producer for required input " + std::string(plan.fields[blocked->field].name));
        }
    }
}

// S02 connects every request to exactly one stock balance. Only the accepted pass counts, after
// boundary ownership has removed replays. A single-component proposal always contains a request.
template <class Graph> Evaluation validateBalances(const ExecutionGroup<Graph>& group) {
    for (const auto& input : Graph::plan.inputs) {
        const auto& field = Graph::plan.fields[input.field];
        if (field.stock == graph::noIndex || group.complete[input.node] || !group.complete[field.producer]) {
            continue;
        }
        bool requested = true;
        dispatch<Graph>(field.producer, [&]<std::size_t node>() {
            visitOutputs<Graph, node>(group.results, [&](std::uint32_t index, const auto& output) {
                if constexpr (std::same_as<decltype(output.value),
                                           std::vector<simulation::transfer::TransferRequest>>) {
                    if (index == input.field) {
                        requested = !output.value.empty();
                    }
                }
            });
        });
        if (requested) {
            const auto balance = Graph::plan.nodes[input.node].name;
            return reject(group.occurrences[field.producer],
                          "request " + std::string(field.name) + " missing completed balance " + std::string(balance));
        }
    }
    return {};
}
} // namespace derivean::engine::execution::detail
