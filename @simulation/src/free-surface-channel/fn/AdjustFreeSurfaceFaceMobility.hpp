#pragma once

namespace derivean::simulation::freeSurfaceChannel {

// Velocity uses the square root of the mobile depth fraction as its weight. Removed
// liquid carries its old speed. Added liquid dilutes the momentum at constant impulse.
[[nodiscard]] inline double adjustFreeSurfaceFaceMobility(double oldWeight, double newWeight,
    double referenceFaceMass, double& weightedVelocity) noexcept {
    if (oldWeight == newWeight) return 0.0;
    const double ratio = newWeight < oldWeight ? newWeight / oldWeight : oldWeight / newWeight;
    const double heating = 0.5 * referenceFaceMass * weightedVelocity * weightedVelocity * (1.0 - ratio) * (1.0 + ratio);
    weightedVelocity *= ratio;
    return heating;
}

} // namespace derivean::simulation::freeSurfaceChannel
