#pragma once

namespace derivean::simulation::thermalCirculation {

struct ThermalCirculationLoop {
    double legHeightMeters;
    double returnLengthMeters;
    double channelWidthMeters;
    double gapMeters;
    double leftDensityKilogramsPerCubicMeter;
    double rightDensityKilogramsPerCubicMeter;
    double gravityMetersPerSecondSquared;
    double dynamicViscosityPascalSeconds;
};

} // namespace derivean::simulation::thermalCirculation
