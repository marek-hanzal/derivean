#pragma once
#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include <expected>

namespace derivean::engine::execution::detail {
template <class Graph>
bool hasPrevious(const ExecutionGroup<Graph>& group, std::size_t reader, const graph::PlannedIteration& edge) {
    // A subgraph can be activated for the first time on a late iteration of its enclosing loop.
    return group.previouslyComplete[reader] && group.previouslyComplete[Graph::plan.fields[edge.next].producer];
}

// Bind each parameter to one checked edge. Iterations carry the value between differently named ports.
template <class Graph, std::size_t field, typename Input>
std::expected<Input, std::string> inputValue(const ExecutionGroup<Graph>& group, const Occurrence& occurrence,
                                             const auto& bindings, const auto& state) {
    constexpr auto port = Graph::plan.fields[field];
    if constexpr (port.origin == graph::Origin::committed) {
        return bindings.read(std::type_identity<Input>{}, state, occurrence);
    } else if constexpr (port.origin == graph::Origin::previous) {
        constexpr auto edge = iterationFor<Graph, field>;
        if (hasPrevious(group, occurrence.node, edge)) {
            return Input{outputAt<edge.next>(group.previous).value};
        }
        constexpr auto initial = Graph::plan.fields[edge.initial];
        if constexpr (initial.origin == graph::Origin::committed) {
            using First = graph::Field<graph::Name<initial.name.size() + 1>{initial.name}, initial.quantity,
                                       initial.scope, initial.origin>;
            const auto first = bindings.read(std::type_identity<First>{}, state, occurrence);
            if (!first) {
                return std::unexpected(first.error());
            }
            return Input{first->value};
        } else {
            return Input{outputAt<edge.initial>(group.results).value};
        }
    } else {
        return outputAt<field>(group.results);
    }
}

template <class Graph, std::size_t node, typename Result, typename... Arguments, std::size_t... parameters>
void evaluateInputs(ExecutionGroup<Graph>& group, const auto& bindings, const auto& state,
                    Result (*calculate)(Arguments...), std::index_sequence<parameters...>) {
    const auto& occurrence = group.occurrences[node];
    const auto inputs = std::tuple{inputValue<Graph, Graph::plan.inputs[inputOffsets<Graph>[node] + parameters].field,
                                              std::remove_cvref_t<Arguments>>(group, occurrence, bindings, state)...};
    auto& error = group.errors[node];
    const auto check = [&](const auto& input) {
        if (!input) {
            error = input.error().empty() ? "source binding failed" : input.error();
            return false;
        }
        return true;
    };
    if ((check(std::get<parameters>(inputs)) && ...)) {
        std::get<node>(group.results.values).emplace(calculate(*std::get<parameters>(inputs)...));
    }
}

template <class Graph>
void evaluateNode(ExecutionGroup<Graph>& group, std::size_t node, const auto& bindings, const auto& state) {
    try {
        dispatch<Graph>(node, [&]<std::size_t index>() {
            constexpr auto count = inputOffsets<Graph>[index + 1] - inputOffsets<Graph>[index];
            evaluateInputs<Graph, index>(group, bindings, state, Calculation<Graph, index>::calculate,
                                         std::make_index_sequence<count>{});
        });
    } catch (const std::exception& failure) {
        group.errors[node] = std::string("calculation failed: ") + failure.what();
    } catch (...) {
        group.errors[node] = "unknown calculation failure";
    }
}

template <class Graph> bool ready(const ExecutionGroup<Graph>& group, std::size_t node) {
    if (!group.active[node] || group.complete[node]) {
        return false;
    }
    for (auto index = inputOffsets<Graph>[node]; index < inputOffsets<Graph>[node + 1]; ++index) {
        auto field = Graph::plan.inputs[index].field;
        if (Graph::plan.fields[field].origin == graph::Origin::previous) {
            const auto& edge = *std::ranges::find(Graph::plan.iterations, field, &graph::PlannedIteration::previous);
            if (hasPrevious(group, node, edge)) {
                continue;
            }
            field = edge.initial;
        }
        const auto producer = Graph::plan.fields[field].producer;
        if (producer != graph::noIndex && !group.complete[producer]) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::engine::execution::detail
