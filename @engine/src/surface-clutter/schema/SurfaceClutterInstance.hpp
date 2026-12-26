#pragma once

#include <cstdint>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceClutter {

// Authoritative deterministic surface-clutter rock/cobble/slab/pebble-cluster instance grounded in chart coordinates.
struct SurfaceClutterInstance {
    glm::dvec3 chartPositionMeters{0.0, 0.0, 0.0};
    glm::quat orientationChart{1.0f, 0.0f, 0.0f, 0.0f};
    glm::vec3 mineralAlbedoRgb{0.28f, 0.26f, 0.24f};
    float uniformScaleMeters = 0.5f;
    float snowCoverFraction = 0.0f;
    float wetnessFraction = 0.0f;
    float dustOrMossCollarFraction = 0.0f;
    float surfaceTemperatureKelvin = 288.0f;
    std::uint8_t archetypeIndex = 0U;
    std::uint8_t detailLayerIndex = 0U;
    std::uint8_t collarMaterialMode = 0U;
};

} // namespace derivean::engine::surfaceClutter
