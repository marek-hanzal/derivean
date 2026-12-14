#pragma once
#include "matter-contact/fn/ContactPolygon.hpp"

namespace derivean::world::moving {
struct ContactInstant {
    double timeFraction;
    ExactPosition positionMeters;
    ContactPolygon polygonMeters;
    Vector3Double unitNormalFromFirst;
};
} // namespace derivean::world::moving
