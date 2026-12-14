#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct MotionIntegral {
    double kineticEnergyJoules = 0;
    world::Vector3Double angularMomentumKilogramSquareMetersPerSecond{};
};
} // namespace derivean::simulation::motion
