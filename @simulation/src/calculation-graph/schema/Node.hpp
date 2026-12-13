#pragma once
#include "calculation-graph/schema/Name.hpp"

namespace derivean::simulation::graph {
template <Name name, Name subgraph, auto operation, typename Stock = void> struct Node {
    static constexpr auto calculate = operation;
    static constexpr auto identifier = name.view();
};

template <Name name, Name subgraph, auto operation, typename Stock>
using Balance = Node<name, subgraph, operation, Stock>;
} // namespace derivean::simulation::graph
