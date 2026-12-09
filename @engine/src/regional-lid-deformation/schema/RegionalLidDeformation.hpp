#pragma once

#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct RegionalLidDeformation {
    glm::dvec3 east;
    glm::dvec3 up;
    glm::dvec3 south;
    std::size_t firstRegion;
    std::size_t secondRegion;
    // The correction of the second bank is equal and opposite.
    double firstVolumeCorrectionCubicMetersPerSquareMeter;
};

} // namespace derivean::engine::surfaceExplorer
