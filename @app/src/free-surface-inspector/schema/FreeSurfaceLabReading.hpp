#pragma once

#include <cstddef>
#include <span>

namespace derivean::application {

struct FreeSurfaceLabReading {
    std::span<const double> surfaceOffsetsMeters;
    bool flatStart = false;
    bool jumping = false;
    std::size_t solidCells = 0;
    double elapsedSeconds = 0.0;
    double initialReliefMeters = 0.0;
    double centerDepthMeters = 0.0;
    double centerTemperatureKelvin = 0.0;
    double radiatedJoules = 0.0;
    double relativeEnergyDrift = 0.0;
};

} // namespace derivean::application
