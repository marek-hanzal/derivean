#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct MotionWork {
    double pressureWorkJoules = 0; // Positive on compression. Change in internal energy.
    double gravityWorkJoules = 0;  // Positive when gravity adds kinetic energy.
    world::Vector3Double pressureImpulseKilogramMetersPerSecond{};
    world::Vector3Double gravityImpulseKilogramMetersPerSecond{};
    // Integral of the S05 volume load, before shared-node reactions. Used to scale work only.
    world::Vector3Double gravityLoadImpulseKilogramMetersPerSecond{};
};
} // namespace derivean::simulation::motion
