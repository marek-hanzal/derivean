#pragma once

namespace derivean::simulation::planeCouetteFlow {

struct PlaneCouetteInput {
    double gapMeters;
    double wallAreaSquareMeters;
    double dynamicViscosityPascalSeconds;
    double movingWallSpeedMetersPerSecond;
};

} // namespace derivean::simulation::planeCouetteFlow
