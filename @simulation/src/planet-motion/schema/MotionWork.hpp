#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct MotionWork {
    double pressureWorkJoules = 0; // Positive on compression. Change in internal energy.
    double gravityWorkJoules = 0;  // Positive when gravity adds kinetic energy.
    world::Vector3Double pressureImpulseKilogramMetersPerSecond{};
    world::Vector3Double gravityImpulseKilogramMetersPerSecond{};
};
} // namespace derivean::simulation::motion
