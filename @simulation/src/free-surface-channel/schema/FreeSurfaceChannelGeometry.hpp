#pragma once

namespace derivean::simulation::freeSurfaceChannel {

struct FreeSurfaceChannelGeometry {
    double cellLengthMeters;
    double widthMeters;
    double referenceDepthMeters;
    double densityKilogramsPerCubicMeter;
    double gravityMetersPerSecondSquared;
};

} // namespace derivean::simulation::freeSurfaceChannel
