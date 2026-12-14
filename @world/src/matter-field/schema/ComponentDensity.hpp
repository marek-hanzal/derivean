#pragma once
#include <cstdint>

namespace derivean::world {
struct ComponentDensity {
    std::uint32_t component;
    double kilogramsPerCubicMeter;
};
} // namespace derivean::world
