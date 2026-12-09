#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceHeatingPatch {
    engine::surfaceExplorer::SurfaceRelief relief;
    std::array<glm::vec3, ::derivean::simulation::postImpact::postImpactPatchColumnCount> emission;
};

} // namespace derivean::render::world
