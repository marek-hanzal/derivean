#pragma once
#include "moving-contact/fn/Projection.hpp"
#include <utility>
#include <vector>

namespace derivean::world::moving {
struct AxisProjection {
    ContactAxis axis;
    std::vector<std::pair<Edge, Cubic>> distances;
};
} // namespace derivean::world::moving
