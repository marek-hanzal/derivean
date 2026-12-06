#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct WorldFragmentUniforms {
    glm::vec4 viewFlags{0.0f, 0.0f, 0.0f, 0.0f}; // x = isOrbitalGlobeView [0/1]
    glm::vec4 shadingDirection{0.4f, 0.85f, 0.35f, 0.0f};
};

} // namespace derivean::render::world
