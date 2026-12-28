#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct ShorelineBlendCornerSample {
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float accretedBedThicknessMeters = 0.0f;
    float surfaceVelocityEastMetersPerSecond = 0.0f;
    float surfaceVelocitySouthMetersPerSecond = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f, 0.0f, 0.0f};
    double bilinearWeight = 0.0;
    bool wasInitiallyWater = false;
};

} // namespace derivean::engine::surfaceExplorer
