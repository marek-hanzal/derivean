#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::simulation::gravity::slender {
struct SlenderAxis {
    world::Vector3Double direction;
    world::Vector3Double midpointMeters;
    double halfLengthMeters;
    std::array<world::Vector3Double, 2> oppositeEdgeMeters;
};
} // namespace derivean::simulation::gravity::slender
