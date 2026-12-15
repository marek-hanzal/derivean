#pragma once
#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include <optional>
#include <tuple>

namespace derivean::engine::execution::detail {
namespace graph = simulation::graph;
namespace interval = simulation::interval;

template <class Graph, std::size_t node> using Calculation = typename Graph::template Operation<node>;

template <typename Result, typename... Inputs> auto resultOf(Result (*)(Inputs...)) -> std::optional<Result>;

template <class Graph, std::size_t... nodes>
auto resultsFor(std::index_sequence<nodes...>)
    -> std::tuple<decltype(resultOf(Calculation<Graph, nodes>::calculate))...>;

template <class Graph> struct PassResults {
    decltype(resultsFor<Graph>(std::make_index_sequence<Graph::plan.nodes.size()>{})) values;
};
} // namespace derivean::engine::execution::detail
