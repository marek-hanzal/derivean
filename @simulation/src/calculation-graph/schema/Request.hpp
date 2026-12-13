#pragma once
#include "calculation-graph/schema/Field.hpp"
#include "calculation-graph/schema/Transfer.hpp"

namespace derivean::simulation::graph {
template <Name name, typename Stock> struct Request {
    Transfer<world::ComponentMass> value;
};
} // namespace derivean::simulation::graph
