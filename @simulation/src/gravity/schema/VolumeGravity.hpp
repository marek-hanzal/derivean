#pragma once
#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity {
// Apply the force at the volume centroid and the remaining couple about that same point.
struct VolumeGravity {
    core::Vector3Double centroidMeters;
    core::Vector3Double meanAccelerationMetersPerSecondSquared;
    core::Vector3Double forceNewtons;
    core::Vector3Double torqueAboutCentroidNewtonMeters;
    double selfEnergyJoules;
};
} // namespace derivean::simulation::gravity
