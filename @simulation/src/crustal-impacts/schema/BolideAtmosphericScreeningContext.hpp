#pragma once

namespace derivean::simulation::crustalImpacts {

// Shared atmospheric entry and target parameters for single-species broken power-law fluence screening.
struct BolideAtmosphericScreeningContext {
    double surfaceAirDensityKilogramsPerCubicMeter = 0.0;
    double scaleHeightMeters = 100.0;
    double nominalSpeedMetersPerSecond = 0.0;
    double entryAngleRadians = 0.0;
    double sineEntryAngle = 1.0;
    double projectileDensityKilogramsPerCubicMeter = 3300.0;
    double minimumTargetCraterDiameterMeters = 0.0;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double targetDensityKilogramsPerCubicMeter = 2950.0;
};

} // namespace derivean::simulation::crustalImpacts
