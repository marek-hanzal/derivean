#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Compact 32-byte GPU instanced clutter record consumed by SurfaceClutter.vert:
//   positionAndScale       = (chartEastMeters, elevationMeters, chartSouthMeters, uniformScaleMeters)
//   orientationAndMaterial = (canonicalQuaternionX, canonicalQuaternionY, canonicalQuaternionZ,
//   packedMaterialSafeFloat)
struct alignas(16) SurfaceClutterGpuInstance {
    glm::vec4 positionAndScale{0.0f, 0.0f, 0.0f, 1.0f};
    glm::vec4 orientationAndMaterial{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(SurfaceClutterGpuInstance) == 32U);

} // namespace derivean::render::world
