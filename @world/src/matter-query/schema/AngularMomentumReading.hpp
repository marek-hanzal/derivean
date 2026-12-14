#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {
struct AngularMomentumReading {
    Vector3Double originMeters;
    Vector3Double kilogramMetersSquaredPerSecond;
};
} // namespace derivean::world
