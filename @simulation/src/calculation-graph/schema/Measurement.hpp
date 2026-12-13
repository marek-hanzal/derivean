#pragma once
#include "calculation-graph/constant/FieldKinds.hpp"
#include <string_view>

namespace derivean::simulation::graph {
template <typename Value> struct Measurement {
    using ValueType = Value;
    std::string_view unit;
    Shape shape;
};
} // namespace derivean::simulation::graph
