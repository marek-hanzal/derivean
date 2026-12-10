#pragma once

#include "gravity/fn/ComputeHomogeneousSphereGravity.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"

namespace derivean::simulation::postImpact {

// The reference mantle is uniform, with the core's excess mass concentrated inside the sampled radii.
[[nodiscard]] constexpr double integratePostImpactMantleGravity(double shallowDepthMeters,
                                                                double deepDepthMeters) noexcept {
    constexpr double excessCoreMass = coreMassKilograms - coreVolumeCubicMeters * mantleDensityKilogramsPerCubicMeter;
    constexpr double surfaceGravityForMantleDensity = gravity::computeHomogeneousSphereGravityMetersPerSecondSquared(
        surfaceRadiusMeters, mantleDensityKilogramsPerCubicMeter);
    const double outerRadiusMeters = surfaceRadiusMeters - shallowDepthMeters;
    const double innerRadiusMeters = surfaceRadiusMeters - deepDepthMeters;
    return (deepDepthMeters - shallowDepthMeters) *
           (0.5 * surfaceGravityForMantleDensity *
                (outerRadiusMeters / surfaceRadiusMeters + innerRadiusMeters / surfaceRadiusMeters) +
            gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                (excessCoreMass / outerRadiusMeters) / innerRadiusMeters);
}

} // namespace derivean::simulation::postImpact
