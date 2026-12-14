#pragma once
#include "calculation-execution/schema/PassResults.hpp"

namespace derivean::engine::execution::detail {
// The compiler already sorted the DAG and retained parameter order. These offsets are a projection of that plan.
template <class Graph>
inline constexpr auto inputOffsets = [] {
    std::array<std::size_t, Graph::plan.nodes.size() + 1> offsets{};
    for (const auto& input : Graph::plan.inputs) {
        ++offsets[input.node + 1];
    }
    for (std::size_t index = 1; index < offsets.size(); ++index) {
        offsets[index] += offsets[index - 1];
    }
    return offsets;
}();

template <class Graph, std::size_t field>
inline constexpr auto iterationFor = [] {
    for (auto iteration : Graph::plan.iterations) {
        if (iteration.previous == field) {
            return iteration;
        }
    }
    return graph::PlannedIteration{graph::noIndex, graph::noIndex, graph::noIndex};
}();

template <class Graph, std::size_t field>
using PlannedField =
    graph::Field<graph::Name<Graph::plan.fields[field].name.size() + 1>{Graph::plan.fields[field].name},
                 Graph::plan.fields[field].quantity, Graph::plan.fields[field].scope, Graph::plan.fields[field].origin>;

template <std::size_t field, class Graph> const auto& outputAt(const PassResults<Graph>& results) {
    constexpr auto producer = Graph::plan.fields[field].producer;
    constexpr auto destinations = Graph::template outputFields<producer>;
    constexpr auto offset = std::ranges::find(destinations, field) - destinations.begin();
    static_assert(offset < destinations.size());
    const auto& result = std::get<producer>(results.values).value();
    if constexpr (requires { std::get<0>(result); }) {
        return std::get<offset>(result);
    } else {
        return result;
    }
}

template <class Graph, std::size_t node> void visitOutputs(auto& results, auto&& visitor) {
    constexpr auto destinations = Graph::template outputFields<node>;
    auto& result = std::get<node>(results.values).value();
    if constexpr (requires { std::get<0>(result); }) {
        [&]<std::size_t... indices>(std::index_sequence<indices...>) {
            (visitor(destinations[indices], std::get<indices>(result)), ...);
        }(std::make_index_sequence<destinations.size()>{});
    } else {
        visitor(destinations[0], result);
    }
}

template <class Graph, typename Function> void dispatch(std::size_t node, Function&& function) {
    static constexpr auto calls = []<std::size_t... indices>(std::index_sequence<indices...>) {
        using Call = void (*)(Function&);
        return std::array<Call, sizeof...(indices)>{+[](Function& selected) {
            selected.template operator()<indices>();
        }...};
    }(std::make_index_sequence<Graph::plan.nodes.size()>{});
    calls.at(node)(function);
}
} // namespace derivean::engine::execution::detail
