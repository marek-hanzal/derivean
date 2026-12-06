#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::camera {

struct CameraRay {
    glm::vec3 origin{0.0f, 0.0f, 0.0f};
    glm::vec3 directionUnit{0.0f, 0.0f, -1.0f};
};

} // namespace derivean::engine::camera
