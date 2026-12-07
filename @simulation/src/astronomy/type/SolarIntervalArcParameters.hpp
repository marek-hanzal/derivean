#pragma once

namespace derivean::simulation::astronomy {

// Precomputed FP64 parameters for exact continuous phase-aware solar insolation integration over [t0, t0 + dt].
// Wrapping startSubsolarWestRadians and startOrbitalLongitudeRadians into (-pi, +pi] and splitting
// deltaHourAngle into (fullSolarDayCount, remainderDeltaHourAngleRadians) preserves full 24-bit FP32
// precision on GPU from 16 ms frames all the way to 4.5 Gyr while tracking evolving orbital declination (#79, #80).
struct SolarIntervalArcParameters {
    double solarConstantWattsPerSquareMeter = 0.0;
    double midpointDeclinationRadians = 0.0;
    double startOrbitalLongitudeRadians = 0.0;
    double deltaOrbitalLongitudeRadians = 0.0;
    double sineAxialObliquity = 0.0;
    double startSubsolarWestRadians = 0.0;
    double fullSolarDayCount = 0.0;
    double remainderDeltaHourAngleRadians = 0.0;
    double totalDeltaHourAngleRadians = 0.0;
};

} // namespace derivean::simulation::astronomy
