#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorerView {
    glm::dvec3 eyeMeters;
    glm::dvec3 look;
    glm::dvec3 right;
    glm::dvec3 radialUp;
};

} // namespace derivean::engine::surfaceExplorer
