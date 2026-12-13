#pragma once
#include "calculation-graph/constant/FieldKinds.hpp"
#include <string_view>

namespace derivean::simulation::graph {
struct PlannedField {
    std::string_view name;
    std::string_view unit;
    Quantity quantity{};
    Shape shape{};
    Scope scope{};
    Origin origin{};
    std::uint32_t producer = noIndex;
    std::uint32_t stock = noIndex;
    bool published = false;
    bool operator==(const PlannedField&) const = default;
};
} // namespace derivean::simulation::graph
