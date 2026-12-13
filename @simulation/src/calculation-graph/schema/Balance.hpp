#pragma once
#include "calculation-graph/schema/Node.hpp"

namespace derivean::simulation::graph {
template <Name name, Name subgraph, auto operation, typename Stock> struct Balance : Node<name, subgraph, operation> {};
} // namespace derivean::simulation::graph
