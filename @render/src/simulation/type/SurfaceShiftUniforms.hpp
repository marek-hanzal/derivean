#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::simulation {

struct SurfaceShiftUniforms {
    glm::ivec4 shiftColumnsEastPerDomain{0, 0, 0, 0};
    glm::ivec4 shiftColumnsNorthPerDomain{0, 0, 0, 0};
};

} // namespace derivean::render::simulation
