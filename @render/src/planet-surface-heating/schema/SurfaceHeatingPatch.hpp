#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceHeatingPatch {
    engine::surfaceExplorer::SurfaceRelief relief;
    glm::vec3 westEmission;
    glm::vec3 eastEmission;
};

} // namespace derivean::render::world
