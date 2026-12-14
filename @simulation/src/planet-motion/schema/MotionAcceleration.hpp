#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct MotionAcceleration {
    world::Vector3Double pressureMetersPerSecondSquared;
    world::Vector3Double gravityMetersPerSecondSquared;
};
} // namespace derivean::simulation::motion
