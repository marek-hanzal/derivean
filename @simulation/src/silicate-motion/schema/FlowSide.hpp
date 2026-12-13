#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::simulation::motion {
struct FlowSide {
    std::uint32_t left{};
    std::uint32_t right{};
    world::Vector3Double normal{};
    double areaPerSquaredRadiusDifference{};
    double angularDistance{};
    unsigned leftSide{};
    unsigned rightSide{1};
};
} // namespace derivean::simulation::motion
