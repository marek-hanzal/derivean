#pragma once

#include "calculation-graph/schema/Node.hpp"

namespace derivean::core::graph {

template <Name name, Name subgraph, auto operation, typename Stock> struct Balance : Node<name, subgraph, operation> {};

} // namespace derivean::core::graph
