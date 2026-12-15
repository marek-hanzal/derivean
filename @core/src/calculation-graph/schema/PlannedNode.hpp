#pragma once

#include "calculation-graph/constant/FieldKinds.hpp"

#include <string_view>

namespace derivean::core::graph {

struct PlannedNode {
    std::string_view name;
    std::string_view subgraph;
    std::uint32_t level = 0;
    std::uint32_t stock = noIndex;
    bool operator==(const PlannedNode&) const = default;
};

} // namespace derivean::core::graph
