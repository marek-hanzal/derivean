#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

struct SurfaceMeasure {
    double area{};
    Vector3Double vector{};
};

} // namespace derivean::world
