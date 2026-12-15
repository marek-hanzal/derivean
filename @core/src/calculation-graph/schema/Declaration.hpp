#pragma once

#include "calculation-graph/schema/PlannedNode.hpp"
#include "calculation-graph/schema/Port.hpp"

#include <span>

namespace derivean::core::graph::detail {

enum class Kind { source, operation, publication, iteration, wake };

// Only used while compiling. Function signatures and symbolic links do not survive into Plan.
template <typename QuantityType> struct Declaration {
    Kind kind;
    bool balance = false;
    bool returnsReference = false;
    PlannedNode node{};
    std::span<const Port<QuantityType>> inputs{};
    std::span<const Port<QuantityType>> outputs{};
    Port<QuantityType> port{};
    Port<QuantityType> initial{};
    Port<QuantityType> next{};
    std::string_view recipient{};
};

} // namespace derivean::core::graph::detail
