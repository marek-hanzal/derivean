#pragma once

#include <cstddef>

namespace derivean::simulation::planet {

struct ThermalContact {
    std::size_t first{};
    std::size_t second{};
    double areaOverDistanceMeters{};
};

} // namespace derivean::simulation::planet
