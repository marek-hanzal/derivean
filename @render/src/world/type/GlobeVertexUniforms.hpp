#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct GlobeVertexUniforms {
    glm::mat4 viewProjectionMatrix{1.0f};
    glm::vec4 globeParameters{10.0f, 2000.0f, 0.008f, 0.0f};
};

} // namespace derivean::render::world
