#pragma once

#include "calculation-graph/schema/Name.hpp"

namespace derivean::core::graph {

template <Name name, Name subgraph, auto operation> struct Node {
    static constexpr auto calculate = operation;
    static constexpr auto identifier = name.view();
};

} // namespace derivean::core::graph
