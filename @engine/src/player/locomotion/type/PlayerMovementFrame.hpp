#pragma once

#include "math/type/Vector3Double.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::player {

struct PlayerMovementFrame {
    float stepDeltaSeconds;
    glm::vec3 forwardDirection;
    glm::vec3 horizontalForwardDirection;
    glm::vec3 rightDirection;
    float eyeHeightMeters;
    float groundHeightMeters;
    float startEastMeters;
    float startNorthMeters;
    float feetHeightMeters;
    simulation::math::Vector3Double previousEastAxis;
    simulation::math::Vector3Double previousNorthAxis;
    float waveRiseLeadMeters;
};

} // namespace derivean::engine::player
