#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Physically grounded directional solar, 3-lobe sky hemisphere, ground bounce, and AgX exposure state
// evaluated from the authoritative local ENU solar vector (Kasten & Young 1989; Bennett 1982).
struct SkyLightingState {
    glm::vec3 sunDirectionEnu{0.4f, 0.85f, 0.35f};
    glm::vec3 sunDirect{2.6f, 2.5f, 2.3f};
    glm::vec3 skyAmbient{0.24f, 0.44f, 0.78f};
    glm::vec3 skySide{0.76f, 0.80f, 0.86f};
    glm::vec3 skyAnti{0.26f, 0.46f, 0.82f};
    glm::vec3 groundBounce{0.18f, 0.16f, 0.13f};
    float exposure = 0.94f;
    float sunElevationSine = 0.85f;
};

} // namespace derivean::render::world
