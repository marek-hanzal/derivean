#pragma once
#include "calculation-graph/schema/PlannedNode.hpp"
#include "calculation-graph/schema/Port.hpp"
#include <span>

namespace derivean::simulation::graph::detail {
enum class Kind { source, operation, publication, iteration, wake };

// Only used while compiling. Function signatures and symbolic links do not survive into Plan.
struct Declaration {
    Kind kind;
    bool balance = false;
    bool returnsReference = false;
    PlannedNode node{};
    std::span<const Port> inputs{};
    std::span<const Port> outputs{};
    Port port{};
    Port initial{};
    Port next{};
    std::string_view recipient{};
};
} // namespace derivean::simulation::graph::detail
