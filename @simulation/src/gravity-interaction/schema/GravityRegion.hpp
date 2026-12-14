#pragma once
#include "gravity-interaction/schema/GravityInteraction.hpp"
#include <array>
#include <cstddef>

namespace derivean::simulation::gravity {
template <std::size_t cornerCount> struct GravityRegion {
    std::array<world::Vector3Double, cornerCount> cornersMeters;
    double fraction;
    GravityInteraction coarse;
    GravityInteraction fine;
};
} // namespace derivean::simulation::gravity
