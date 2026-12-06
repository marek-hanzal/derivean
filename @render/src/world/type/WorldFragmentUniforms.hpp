#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct WorldFragmentUniforms {
    glm::vec4 renderParameters{0.0f, 1.0f, 1.0f, 0.0f};
    glm::vec4 cameraDirection{0.4f, 0.85f, 0.35f, 0.0f};
};

} // namespace derivean::render::world
