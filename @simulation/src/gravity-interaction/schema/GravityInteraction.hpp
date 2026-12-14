#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity {
struct GravityInteraction {
    double energyJoules{};
    world::Vector3Double forceOnFirstNewtons;
    world::Vector3Double firstTorqueNewtonMeters;
    world::Vector3Double secondTorqueNewtonMeters;
};
} // namespace derivean::simulation::gravity
