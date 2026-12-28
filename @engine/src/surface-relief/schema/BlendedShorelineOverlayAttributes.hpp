#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct BlendedShorelineOverlayAttributes {
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float shorelineOccupancyBlend = 1.0f;
    float wetCornerWeight = 1.0f;
    float waveExposureFraction = 1.0f;
    float shallowWaterBreakingFoamFraction = 0.0f;
    float surfaceVelocityEastMetersPerSecond = 0.0f;
    float surfaceVelocitySouthMetersPerSecond = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f, 0.0f, 0.0f};
};

} // namespace derivean::engine::surfaceExplorer
