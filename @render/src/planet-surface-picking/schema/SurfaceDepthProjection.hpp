#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceDepthProjection {
    glm::mat4 cameraRelativeViewProjection{1.0f};
    glm::dvec3 eyeMeters{};
};

} // namespace derivean::render::world
