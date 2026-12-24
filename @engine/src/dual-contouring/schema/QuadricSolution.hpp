#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

struct QuadricSolution {
    glm::dvec3 positionMeters{};
    double residualErrorSquareMeters = 0.0;
    std::uint8_t effectiveRank = 0U;
    bool clampedToCellBounds = false;
};

} // namespace derivean::engine::dualContouring
