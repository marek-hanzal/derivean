#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Separated solid-seabed, submerged sea-ice keel, and pure continuous liquid water attributes at one surface sample.
struct TranslucentWaterSample {
    double solidBedElevationMeters = 0.0;
    double stillWaterReferenceElevationMeters = 0.0;
    double liquidWaterElevationMeters = 0.0;
    double waterDepthMeters = 0.0;
    double seaIceFreeboardDeltaMeters = 0.0;
    double seaIceDraftMeters = 0.0;
    float effectiveSeaIceBlend = 0.0f;
    float breakingFoamFraction = 0.0f;
    float waveExposureFraction = 1.0f;
    float velocityEastChartMetersPerSecond = 0.0f;
    float velocitySouthChartMetersPerSecond = 0.0f;
    float waterTemperatureKelvin = 0.0f;
    float seabedWetnessFraction = 1.0f;
    glm::vec3 dryBedAlbedoRgb{0.0f};
    glm::vec3 seaIceSurfaceAlbedoRgb{0.0f};
    bool hasWater = false;
    bool hasNearbyWaterSurface = false;
    bool inSeaIceZone = false;
    bool hasSolidBedElevation = false;
};

} // namespace derivean::render::world
