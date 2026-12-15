#pragma once

#include "calculation-graph/constant/FieldKinds.hpp"
#include "calculation-graph/schema/Name.hpp"
#include "calculation-graph/schema/QuantityTraits.hpp"

namespace derivean::core::graph {

template <Name name, auto quantity, Scope scope, Origin origin = Origin::intermediate> struct Field {
    using QuantityType = decltype(quantity);
    typename decltype(QuantityTraits<QuantityType>::template measure<quantity>())::ValueType value;
};

} // namespace derivean::core::graph
