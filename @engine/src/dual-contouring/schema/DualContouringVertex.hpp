#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

struct DualContouringVertex {
    glm::vec3 positionMeters{};
    glm::vec3 unitNormal{0.0f, 1.0f, 0.0f};
    glm::vec2 localTextureCoordinates{};
};

} // namespace derivean::engine::dualContouring
