#pragma once

#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Per-column authoritative planetary surface wind, upwind ocean fetch, and JONSWAP / Pierson-Moskowitz sea state.
struct ColumnOceanWindWaveSample {
    float windSpeedTenMetersPerSecond = 0.0f;
    float equivalentEarthWindSpeedMetersPerSecond = 0.0f;
    float fetchMeters = 0.0f;
    float significantWaveHeightMeters = 0.0f;
    float peakWavePeriodSeconds = 0.0f;
    float peakWavelengthMeters = 0.0f;
    float dominantWaveDirectionX = 0.0f;
    float dominantWaveDirectionY = 0.0f;
    float dominantWaveDirectionZ = 0.0f;
    float marginalIcePenetrationMeters = 0.0f;
    float seaIceFlexuralBreakupFraction = 0.0f;
};

struct PlanetaryOceanWindWaveField {
    double surfaceGravityMetersPerSecondSquared = 9.80665;
    double airDensityKilogramsPerCubicMeter = 0.0;
    double airToWaterDensityRatio = 0.0;
    std::vector<ColumnOceanWindWaveSample> columnSamples;
    bool hasAnyWindWaves = false;
};

} // namespace derivean::simulation::columnHydrosphere
