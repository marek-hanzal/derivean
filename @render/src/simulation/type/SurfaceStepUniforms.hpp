#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct SurfaceStepUniforms {
    glm::vec4 domainSpacingsMeters{0.125f, 1.0f, 8.0f, 64.0f};
    glm::vec4 domainReferenceDepthsMeters{4.0f, 16.0f, 64.0f, 256.0f};
    glm::vec4 domainStepDeltaSeconds{0.004f, 0.016f, 0.016f, 0.016f};
    glm::vec4 physicsParameters{9.81f, 0.0025f, 1.0f / 2900.0f, 0.0f};
};

} // namespace derivean::render::simulation
