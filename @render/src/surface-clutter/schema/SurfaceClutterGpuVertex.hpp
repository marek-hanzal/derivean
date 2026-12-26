#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Aligned 32-byte static clutter archetype vertex record for uniform storage-buffer loads on Metal and DXIL:
//   localPositionAndBasalContact = (localPositionX, localPositionY, localPositionZ, basalContactFactor)
//   localNormalAndReserved       = (localUnitNormalX, localUnitNormalY, localUnitNormalZ, 0.0)
struct alignas(16) SurfaceClutterGpuVertex {
    glm::vec4 localPositionAndBasalContact{0.0f, 0.0f, 0.0f, 1.0f};
    glm::vec4 localNormalAndReserved{0.0f, 1.0f, 0.0f, 0.0f};
};

static_assert(sizeof(SurfaceClutterGpuVertex) == 32U);

} // namespace derivean::render::world
