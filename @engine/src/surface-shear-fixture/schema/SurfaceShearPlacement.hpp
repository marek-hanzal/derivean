#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceShearPlacement {
    glm::dvec2 originMeters;
    double carrierDisplacementMeters;
    double specimenDisplacementMeters;
};

} // namespace derivean::engine::surfaceExplorer
