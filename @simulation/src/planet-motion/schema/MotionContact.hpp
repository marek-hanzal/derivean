#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstddef>

namespace derivean::simulation::motion {
struct MotionContact {
    double timeFraction;
    std::size_t firstPoint;
    std::size_t secondPoint;
    world::Vector3Double positionMeters;
    world::Vector3Double unitNormalFromFirst;
};
} // namespace derivean::simulation::motion
