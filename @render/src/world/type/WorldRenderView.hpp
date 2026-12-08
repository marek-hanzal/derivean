#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct WorldRenderView {
    const glm::mat4& viewProjectionMatrix;
    const glm::vec3& cameraPositionMeters;
    const glm::vec3& shadingDirectionUnit;
    float displayPixelScale;
};

} // namespace derivean::render::world
