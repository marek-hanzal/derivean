#pragma once
#include "calculation-graph/schema/Field.hpp"
#include "calculation-graph/schema/Transfer.hpp"
#include "physical-transfer/schema/TransferRequest.hpp"

namespace derivean::simulation::graph {
template <Name name, typename Stock> struct Request {
    Transfer<world::ComponentMass> value;
};

template <Name name, Name stock, Scope scope, Origin origin>
struct Request<name, Field<stock, Quantity::transferStocks, scope, origin>> {
    std::vector<transfer::TransferRequest> value;
};
} // namespace derivean::simulation::graph
