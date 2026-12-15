#pragma once

#include <string_view>

namespace derivean::core::graph {

template <typename Value, typename Shape> struct Measurement {
    using ValueType = Value;
    using ShapeType = Shape;
    std::string_view unit;
    ShapeType shape;
};

} // namespace derivean::core::graph
