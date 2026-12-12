#pragma once

#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::world {
// Wang & Ramamoorthi (2018), equation 25. Summing these oriented edge
// contributions gives the integral of the outward normal over a unit-sphere
// polygon. The chord preserves precision on short arcs near the terminator.
[[nodiscard]] inline Vector3Double sphericalArcMoment(const Vector3Double& first,
                                                      const Vector3Double& second) noexcept {
    const auto normal = computeCrossProduct(first, subtractVectors(second, first));
    const double sine = computeVectorLength(normal);
    if (sine == 0.0) {
        return {};
    }
    const double angle = std::atan2(sine, computeDotProduct(first, second));
    return scaleVector(normal, 0.5 * angle / sine);
}

// Exact spherical triangle solid angle via Van Oosterom & Strackee (1983) / Girard spherical excess.
inline double computeSphericalTriangleSolidAngle(const Vector3Double& vertexA, const Vector3Double& vertexB,
                                                 const Vector3Double& vertexC) noexcept {
    const double numerator = std::abs(computeDotProduct(
        vertexA, computeCrossProduct(subtractVectors(vertexB, vertexA), subtractVectors(vertexC, vertexA))));
    const double denominator = 1.0 + computeDotProduct(vertexA, vertexB) + computeDotProduct(vertexB, vertexC) +
                               computeDotProduct(vertexC, vertexA);
    return 2.0 * std::atan2(numerator, denominator);
}

} // namespace derivean::world
