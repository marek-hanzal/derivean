#pragma once

#include <glm/mat4x4.hpp>

namespace derivean::render::world {

struct WorldVertexUniforms {
    glm::mat4 viewProjectionMatrix{1.0f};
};

} // namespace derivean::render::world
