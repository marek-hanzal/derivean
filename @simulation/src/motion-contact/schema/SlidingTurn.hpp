#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::simulation::motion {
struct SlidingTurn {
    world::Vector3Double axis;
    world::Vector3Double transverse;
    std::array<std::array<double, 4>, 2> transverseFractions{};
    double normalSpeedDifference{};
};
} // namespace derivean::simulation::motion
