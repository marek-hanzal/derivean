#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceLocationMarker {
    glm::dvec3 surfaceDirection;
    glm::dvec3 tangentHeading;
};

} // namespace derivean::render::world
