#pragma once
#include "planet-view/schema/Layer.hpp"
#include <string_view>

namespace derivean::engine::planetView {
struct Scale {
    Layer layer;
    double minimum;
    double maximum;
    std::string_view unit;
};
} // namespace derivean::engine::planetView
