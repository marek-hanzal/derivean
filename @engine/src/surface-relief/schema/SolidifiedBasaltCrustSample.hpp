#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SolidifiedBasaltCrustSample {
    double elevationDeltaMeters = 0.0;
    glm::vec3 matteAlbedoRgb{0.052f, 0.048f, 0.045f};
};

} // namespace derivean::engine::surfaceExplorer
