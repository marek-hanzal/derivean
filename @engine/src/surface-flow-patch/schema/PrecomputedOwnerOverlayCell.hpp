#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Precomputed per-cell overlay values evaluated once per present owner tile per snapshot publish
// so matte diffuse albedo is computed once per tile cell rather than four times per bilinear tap.
struct PrecomputedOwnerOverlayCell {
    double surfaceElevationMeters = 0.0;
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float accretedBedThicknessMeters = 0.0f;
    float breakingFoamFraction = 0.0f;
    float surfaceVelocityEastMetersPerSecond = 0.0f;
    float surfaceVelocitySouthMetersPerSecond = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f};
    std::uint8_t initialWaterMask = 0U;
};

} // namespace derivean::engine::surfaceFlowPatch
