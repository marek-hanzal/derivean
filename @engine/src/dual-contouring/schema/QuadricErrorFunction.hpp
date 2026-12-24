#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

// Symmetric normal-equation accumulator for Hermite plane constraints anchored at referenceOriginMeters
// (Lindstrom 2000; Ju et al. 2002).
struct QuadricErrorFunction {
    glm::dvec3 referenceOriginMeters{};
    double covarianceXX = 0.0;
    double covarianceXY = 0.0;
    double covarianceXZ = 0.0;
    double covarianceYY = 0.0;
    double covarianceYZ = 0.0;
    double covarianceZZ = 0.0;
    glm::dvec3 projectionVector{};
    double offsetSquareSum = 0.0;
    glm::dvec3 massPointSumMeters{};
    std::uint32_t crossingCount = 0U;
};

} // namespace derivean::engine::dualContouring
