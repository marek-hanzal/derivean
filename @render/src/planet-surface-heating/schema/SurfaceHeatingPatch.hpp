#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceHeatingPatch {
    glm::dvec3 east;
    glm::dvec3 up;
    glm::dvec3 south;
    double columnWidthMeters;
    glm::vec3 westEmission;
    glm::vec3 eastEmission;
};

} // namespace derivean::render::world
