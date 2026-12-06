#pragma once

namespace derivean::simulation::planet {

struct PlanetContinuousSample {
    double magmaDepthMeters = 0.0;
    double surfaceElevationOffsetMeters = 0.0;
    double temperatureKelvin = 2200.0;
    double flowSpeedMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::planet
