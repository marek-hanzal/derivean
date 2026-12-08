#include "plane-couette-flow/fn/EvaluatePlaneCouetteFlow.hpp"

#include <cmath>

namespace derivean::simulation::planeCouetteFlow {

std::optional<PlaneCouetteResponse> evaluatePlaneCouetteFlow(PlaneCouetteInput input) noexcept {
    if (!std::isfinite(input.gapMeters) || input.gapMeters <= 0.0 ||
        !std::isfinite(input.wallAreaSquareMeters) || input.wallAreaSquareMeters <= 0.0 ||
        !std::isfinite(input.dynamicViscosityPascalSeconds) || input.dynamicViscosityPascalSeconds <= 0.0 ||
        !std::isfinite(input.movingWallSpeedMetersPerSecond)) {
        return std::nullopt;
    }

    const double velocityGradient = input.movingWallSpeedMetersPerSecond / input.gapMeters;
    const double shearStress = input.dynamicViscosityPascalSeconds * velocityGradient;
    const double stationaryWallForce = shearStress * input.wallAreaSquareMeters;
    // At steady state the drive balances the opposite drag on the moving wall.
    const double drivingWallPower = stationaryWallForce * input.movingWallSpeedMetersPerSecond;
    const double gapVolume = input.wallAreaSquareMeters * input.gapMeters;
    const double viscousHeating = input.dynamicViscosityPascalSeconds * (velocityGradient * velocityGradient) * gapVolume;
    if (!std::isfinite(drivingWallPower) || !std::isfinite(viscousHeating)) {
        return std::nullopt;
    }
    return PlaneCouetteResponse{velocityGradient, shearStress, stationaryWallForce, drivingWallPower, viscousHeating};
}

} // namespace derivean::simulation::planeCouetteFlow
