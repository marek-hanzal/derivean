#pragma once

#include "calculation-graph/constant/FieldKinds.hpp"
#include "calculation-graph/schema/QuantityTraits.hpp"

#include <string_view>

namespace derivean::core::graph {

template <typename QuantityType> struct PlannedField {
    using ShapeType = typename QuantityTraits<QuantityType>::ShapeType;
    std::string_view name;
    std::string_view unit;
    QuantityType quantity{};
    ShapeType shape{};
    Scope scope{};
    Origin origin{};
    std::uint32_t producer = noIndex;
    std::uint32_t stock = noIndex;
    bool published = false;
    bool operator==(const PlannedField&) const = default;
};

} // namespace derivean::core::graph
