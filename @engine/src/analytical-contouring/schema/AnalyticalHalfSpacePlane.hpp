#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::analyticalContouring {

// Oriented analytical boundary plane defining the half-space dot(outwardUnitNormal, point - anchorPointMeters) <= 0.
struct AnalyticalHalfSpacePlane {
    glm::dvec3 anchorPointMeters{};
    glm::dvec3 outwardUnitNormal{0.0, 1.0, 0.0};
    double constraintWeight = 1.0;
};

} // namespace derivean::engine::analyticalContouring
