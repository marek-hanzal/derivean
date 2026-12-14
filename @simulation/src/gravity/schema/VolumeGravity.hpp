#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity {
// Apply the force at the volume centroid and the remaining couple about that same point.
struct VolumeGravity {
    world::Vector3Double centroidMeters;
    world::Vector3Double meanAccelerationMetersPerSecondSquared;
    world::Vector3Double forceNewtons;
    world::Vector3Double torqueAboutCentroidNewtonMeters;
    double selfEnergyJoules;
};
} // namespace derivean::simulation::gravity
