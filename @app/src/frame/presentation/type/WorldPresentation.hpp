#pragma once


#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::application::frame {

struct WorldPresentation {
    glm::mat4 viewProjection;
    glm::vec3 cameraPosition;
    glm::vec3 shadingDirection;
};

} // namespace derivean::application::frame
