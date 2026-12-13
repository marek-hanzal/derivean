#pragma once
#include "calculation-graph/fn/Measure.hpp"
#include "calculation-graph/schema/Name.hpp"

namespace derivean::simulation::graph {
template <Name name, Quantity quantity, Scope scope, Origin origin = Origin::intermediate> struct Field {
    typename decltype(measure<quantity>())::ValueType value;
};
} // namespace derivean::simulation::graph
