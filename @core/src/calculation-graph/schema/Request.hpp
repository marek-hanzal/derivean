#pragma once

#include "calculation-graph/schema/Field.hpp"

namespace derivean::core::graph {

template <Name name, typename Stock> struct Request;

template <Name name, Name stockName, auto stockQuantity, Scope scope, Origin origin>
struct Request<name, Field<stockName, stockQuantity, scope, origin>> {
    using QuantityType = decltype(stockQuantity);
    typename QuantityTraits<QuantityType>::template RequestBinding<stockQuantity>::ValueType value;
};

} // namespace derivean::core::graph
