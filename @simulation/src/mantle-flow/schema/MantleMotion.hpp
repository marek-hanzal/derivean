#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::simulation::planet {

struct MantleMotion {
    world::Vector3Double velocityMetersPerSecond{};
    // Signed out of this volume in FacePart side order. The opposite side
    // of an internal contact has the same magnitude with the opposite sign.
    std::array<double, 6> outwardVolumeRateCubicMetersPerSecond{};
};

} // namespace derivean::simulation::planet
