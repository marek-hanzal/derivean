#pragma once
#include "matter-contact/fn/ContactPolygon.hpp"

namespace derivean::world::moving {
struct ContactInstant {
    double timeFraction;
    ExactPosition positionMeters;
    ContactPolygon polygonMeters;
    Vector3Double unitNormalFromFirst;
    // Rational secant within the last time bracket. The support planes differ only by its residual.
    boost::multiprecision::cpp_rational sampleFraction{};
    ExactPosition secondOffsetMeters{};
};
} // namespace derivean::world::moving
