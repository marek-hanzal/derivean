#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) ThermalGlobeUniforms {
    glm::mat4 inverseViewProjection;
    glm::vec4 cameraPositionAndRadius;
    glm::vec4 temperatureEmissivityAndMapCenter;
    glm::vec4 mapScaleAndVisibility;
};
static_assert(sizeof(ThermalGlobeUniforms) == 112U);

} // namespace derivean::render::world
