#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::tectonicRelief {

[[nodiscard]] inline double evaluateSmoothstepUnit(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

[[nodiscard]] inline double interpolateLinear(double startValue, double endValue, double fraction) noexcept {
    return startValue + fraction * (endValue - startValue);
}

[[nodiscard]] inline glm::dvec3 toDoubleVector3(const core::Vector3Double& vector) noexcept {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

[[nodiscard]] inline glm::dvec3 projectUnitTangentVector(const glm::dvec3& vector, const glm::dvec3& normalUnit,
                                                         const glm::dvec3& fallbackUnit) noexcept {
    const glm::dvec3 tangent = vector - normalUnit * glm::dot(vector, normalUnit);
    const double length = glm::length(tangent);
    if (length > 1.0e-9) {
        return tangent / length;
    }
    const glm::dvec3 fallbackTangent = fallbackUnit - normalUnit * glm::dot(fallbackUnit, normalUnit);
    const double fallbackLength = glm::length(fallbackTangent);
    return fallbackLength > 1.0e-9 ? (fallbackTangent / fallbackLength) : glm::dvec3{1.0, 0.0, 0.0};
}

} // namespace derivean::engine::tectonicRelief
