#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include <array>
#include <vector>

namespace derivean::simulation::motion {
struct MotionGravity {
    gravity::GravityMechanics mechanics;
    // Integral of density times barycentric coordinate times acceleration, in S01 corner order.
    std::vector<std::array<world::Vector3Double, 4>> cornerForcesNewtons;
};
} // namespace derivean::simulation::motion
