#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

// Only first and second exchange heat. Each sample can also use one
// adjacent temperature to reconstruct the slope normal to their face.
struct ThermalContact {
    std::uint32_t first{};
    std::uint32_t second{};
    std::uint32_t firstSupport{};
    std::uint32_t secondSupport{};
    double areaOverDistanceMeters{};
    double firstFraction{};
    double secondFraction{};
};

} // namespace derivean::simulation::planet
