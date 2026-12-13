#pragma once
#include "calculation-graph/schema/Diagnostic.hpp"
#include "calculation-graph/schema/Name.hpp"

namespace derivean::simulation::graph::detail {
template <Problem reason, Name node, Name field> struct Connection {};

template <Name node, Name field> struct Connection<Problem::none, node, field> {
    using Accepted = void;
};
} // namespace derivean::simulation::graph::detail
