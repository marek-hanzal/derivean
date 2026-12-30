#pragma once

#include <glm/vec3.hpp>

namespace derivean::render::sparseSdf {

struct PreviousChartFrameBasis {
    glm::dvec3 eastAxis{1.0, 0.0, 0.0};
    glm::dvec3 upAxis{0.0, 1.0, 0.0};
    glm::dvec3 southAxis{0.0, 0.0, 1.0};
    bool valid = false;
};

} // namespace derivean::render::sparseSdf
