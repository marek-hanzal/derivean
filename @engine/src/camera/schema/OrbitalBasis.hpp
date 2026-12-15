#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::camera {

struct OrbitalBasis {
    glm::dvec3 rightDirection{0.0, 0.0, -1.0};
    glm::dvec3 upDirection{0.0, 1.0, 0.0};
    glm::dvec3 backDirection{1.0, 0.0, 0.0};
};

} // namespace derivean::engine::camera
