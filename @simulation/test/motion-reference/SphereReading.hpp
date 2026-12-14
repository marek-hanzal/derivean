#pragma once
#include "planet-motion/schema/MotionResult.hpp"

namespace derivean::simulation::test::motionReference {
struct SphereReading {
    double seconds;
    double radiusMeters;
    double speedMetersPerSecond;
    double internalJoules;
    double kineticJoules;
    double potentialJoules;
    world::Vector3Double centerMeters;
    world::Vector3Double momentumKilogramMetersPerSecond;
    world::Vector3Double angularMomentumKilogramSquareMetersPerSecond;
    std::vector<std::array<world::Vector3Double, 4>> cornerVelocitiesMetersPerSecond;
};

SphereReading readSphere(const world::MaterialFields& initial, const motion::MotionResult& result, double seconds);
} // namespace derivean::simulation::test::motionReference
