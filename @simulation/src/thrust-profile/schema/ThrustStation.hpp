#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

struct ThrustStation {
    // Area swept from the entry edge divided by its length. Both depths are
    // positive inward from the reference sphere, including across a panel seam.
    double distanceMeters{};
    double topDepthMeters{};
    double bottomDepthMeters{};
    world::Vector3Double direction{};
};

} // namespace derivean::simulation::planet
