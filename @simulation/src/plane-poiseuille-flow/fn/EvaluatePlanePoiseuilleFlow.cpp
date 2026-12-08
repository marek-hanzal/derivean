#include "plane-poiseuille-flow/fn/EvaluatePlanePoiseuilleFlow.hpp"

#include <cmath>

namespace derivean::simulation::planePoiseuilleFlow {

std::optional<PlanePoiseuilleResponse> evaluatePlanePoiseuilleFlow(PlanePoiseuilleInput input) noexcept {
    if (!std::isfinite(input.gapMeters) || input.gapMeters <= 0.0 ||
        !std::isfinite(input.channelLengthMeters) || input.channelLengthMeters <= 0.0 ||
        !std::isfinite(input.channelWidthMeters) || input.channelWidthMeters <= 0.0 ||
        !std::isfinite(input.dynamicViscosityPascalSeconds) || input.dynamicViscosityPascalSeconds <= 0.0 ||
        !std::isfinite(input.inletMinusOutletPressurePascals)) {
        return std::nullopt;
    }

    if (input.inletMinusOutletPressurePascals == 0.0) {
        return PlanePoiseuilleResponse{};
    }

    const double openingArea = input.channelWidthMeters * input.gapMeters;
    const double wallArea = input.channelWidthMeters * input.channelLengthMeters;
    const double pressureDropPerMeter = input.inletMinusOutletPressurePascals / input.channelLengthMeters;
    const double wallShearStress = pressureDropPerMeter * (0.5 * input.gapMeters);
    const double wallVelocityGradient = wallShearStress / input.dynamicViscosityPascalSeconds;
    const double centerlineSpeed = wallVelocityGradient * (0.25 * input.gapMeters);
    // The mean of the no-slip parabola is two thirds of its centerline speed.
    const double volumeFlow = (2.0 / 3.0) * centerlineSpeed * openingArea;
    const double forceOnEachWall = wallShearStress * wallArea;
    const double pressureForce = input.inletMinusOutletPressurePascals * openingArea;
    const double pressurePower = input.inletMinusOutletPressurePascals * volumeFlow;
    // The velocity derivative varies linearly from +wallVelocityGradient to its negative.
    // Its mean square across the gap is one third of the wall value squared.
    // Integrate using wall force and the velocity scale across the gap.
    const double viscousHeating = forceOnEachWall * (centerlineSpeed * (4.0 / 3.0));
    if (!std::isfinite(centerlineSpeed) || !std::isfinite(volumeFlow) || !std::isfinite(wallShearStress) ||
        !std::isfinite(forceOnEachWall) || !std::isfinite(pressureForce) ||
        !std::isfinite(pressurePower) || !std::isfinite(viscousHeating)) {
        return std::nullopt;
    }
    return PlanePoiseuilleResponse{centerlineSpeed, volumeFlow, wallShearStress, forceOnEachWall, pressureForce,
        pressurePower, viscousHeating};
}

} // namespace derivean::simulation::planePoiseuilleFlow
