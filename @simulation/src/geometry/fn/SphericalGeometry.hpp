#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::sphere {

// Wang & Ramamoorthi (2018), equation 25. Summing these oriented edge
// contributions gives the integral of the outward normal over a unit-sphere
// polygon. The chord preserves precision on short arcs near the terminator.
[[nodiscard]] inline math::Vector3Double sphericalArcMoment(const math::Vector3Double& first,
                                                            const math::Vector3Double& second) noexcept {
    const auto normal = math::computeCrossProduct(first, math::subtractVectors(second, first));
    const double sine = math::computeVectorLength(normal);
    if (sine == 0.0) {
        return {};
    }
    const double angle = std::atan2(sine, math::computeDotProduct(first, second));
    return math::scaleVector(normal, 0.5 * angle / sine);
}

// Exact spherical triangle solid angle via Van Oosterom & Strackee (1983) / Girard spherical excess.
inline double computeSphericalTriangleSolidAngle(const math::Vector3Double& vertexA, const math::Vector3Double& vertexB,
                                                 const math::Vector3Double& vertexC) noexcept {
    const double numerator = std::abs(math::computeDotProduct(vertexA, math::computeCrossProduct(vertexB, vertexC)));
    const double denominator = 1.0 + math::computeDotProduct(vertexA, vertexB) +
                               math::computeDotProduct(vertexB, vertexC) + math::computeDotProduct(vertexC, vertexA);
    return 2.0 * std::atan2(numerator, denominator);
}

inline double computeGreatCircleArcLengthMeters(const math::Vector3Double& firstDirection,
                                                const math::Vector3Double& secondDirection,
                                                double planetRadiusMeters) noexcept {
    // Chord-length formula avoids catastrophic precision loss in acos(dot) for small separation angles.
    const double halfChord = 0.5 * math::computeVectorLength(math::subtractVectors(firstDirection, secondDirection));
    return (2.0 * std::asin(std::clamp(halfChord, 0.0, 1.0))) * planetRadiusMeters;
}

inline math::Vector3Double computeSphericalCircumcenter(const math::Vector3Double& vertex0,
                                                        const math::Vector3Double& vertex1,
                                                        const math::Vector3Double& vertex2) noexcept {
    const math::Vector3Double edge01 = math::subtractVectors(vertex1, vertex0);
    const math::Vector3Double edge02 = math::subtractVectors(vertex2, vertex0);
    return math::normalizeVector(math::computeCrossProduct(edge01, edge02));
}

inline void computeLocalEastNorthTangents(const math::Vector3Double& unitNormal, math::Vector3Double& eastTangentOut,
                                          math::Vector3Double& northTangentOut) noexcept {
    const math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    math::Vector3Double eastCandidate = math::computeCrossProduct(northPoleAxis, unitNormal);
    if (math::computeVectorLengthSquared(eastCandidate) < 1.0e-12) {
        const math::Vector3Double fallbackAxis{0.0, 0.0, 1.0};
        eastCandidate = math::computeCrossProduct(fallbackAxis, unitNormal);
    }
    eastTangentOut = math::normalizeVector(eastCandidate);
    northTangentOut = math::normalizeVector(math::computeCrossProduct(unitNormal, eastTangentOut));
}

} // namespace derivean::simulation::sphere
