#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {
struct SpaceBox {
    Vector3Double lowerMeters;
    Vector3Double upperMeters;
};
} // namespace derivean::world
