#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceShearBox {
    glm::dvec2 minimumMeters;
    glm::dvec2 maximumMeters;
    double lowerElevationMeters;
    double upperElevationMeters;
};

} // namespace derivean::engine::surfaceExplorer
