#pragma once
#include "vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::world {
struct PointProperties {
    std::uint32_t point;
    double volumeCubicMeters;
    double massKilograms;
    double densityKilogramsPerCubicMeter;
    core::Vector3Double velocityMetersPerSecond;
};
} // namespace derivean::world
