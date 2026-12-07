#pragma once

namespace derivean::simulation::astronomy {

// Precomputed FP64 parameters for exact continuous phase-aware solar insolation integration over [t0, t0 + dt].
// Wrapping startSubsolarWestRadians and startOrbitalLongitudeRadians into (-pi, +pi] and splitting
// the magnitude into full days and a nonnegative remainder preserves GPU precision across live and
// geological steps while tracking evolving declination (#79, #80). The total angle carries the direction.
struct SolarIntervalArcParameters {
    double solarConstantWattsPerSquareMeter = 0.0;
    double midpointDeclinationRadians = 0.0;
    double startOrbitalLongitudeRadians = 0.0;
    double deltaOrbitalLongitudeRadians = 0.0;
    double sineAxialObliquity = 0.0;
    double startSubsolarWestRadians = 0.0;
    double fullSolarDayCount = 0.0;
    double remainderDeltaHourAngleRadians = 0.0;
    double totalDeltaHourAngleRadians = 0.0; // Signed change in local solar hour angle.
};

} // namespace derivean::simulation::astronomy
