#pragma once

#include "space-sky/schema/SpaceSkyLayout.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) ThermalGlobeUniforms {
    glm::mat4 inverseViewProjection;
    glm::vec4 cameraPositionAndRadius;
    glm::vec4 temperatureEmissivityAndMapCenter;
    glm::vec4 mapScaleAndVisibility;
    SpaceSkyLayout spaceSky;
    glm::vec4 surfaceLocationArrow;
};
static_assert(sizeof(ThermalGlobeUniforms) == 208U);

} // namespace derivean::render::world
