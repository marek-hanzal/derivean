#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// GPU-resident camera column written by SurfaceEmitVisibleQuads and reset before each draw.
struct alignas(16) CameraSubmergenceState {
    glm::vec4 depthMaterialAndTemperature{0.0f};
    glm::vec4 outwardSurfaceNormal{0.0f, 1.0f, 0.0f, 0.0f};
};
static_assert(sizeof(CameraSubmergenceState) == 32U);

} // namespace derivean::render::world
