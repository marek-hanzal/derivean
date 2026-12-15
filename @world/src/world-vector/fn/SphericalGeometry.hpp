#pragma once

#include "world-vector/fn/SphericalArea.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {

[[nodiscard]] inline bool finitePosition(const Vector3Double& position) noexcept {
    return std::isfinite(position.coordinateX) && std::isfinite(position.coordinateY) &&
           std::isfinite(position.coordinateZ);
}

[[nodiscard]] inline double computeGreatCircleArcRadians(const Vector3Double& firstDirection,
                                                         const Vector3Double& secondDirection) noexcept {
    // Chord-length formula avoids catastrophic precision loss in acos(dot) for small separation angles.
    const double halfChord = 0.5 * computeVectorLength(subtractVectors(firstDirection, secondDirection));
    return 2.0 * std::asin(std::clamp(halfChord, 0.0, 1.0));
}

[[nodiscard]] inline double computeGreatCircleArcLengthMeters(const Vector3Double& firstDirection,
                                                              const Vector3Double& secondDirection,
                                                              double planetRadiusMeters) noexcept {
    return computeGreatCircleArcRadians(firstDirection, secondDirection) * planetRadiusMeters;
}

[[nodiscard]] inline Vector3Double computeSphericalCircumcenter(const Vector3Double& vertex0,
                                                                const Vector3Double& vertex1,
                                                                const Vector3Double& vertex2) noexcept {
    const Vector3Double edge01 = subtractVectors(vertex1, vertex0);
    const Vector3Double edge02 = subtractVectors(vertex2, vertex0);
    return normalizeVector(computeCrossProduct(edge01, edge02));
}

inline void computeLocalEastNorthTangents(const Vector3Double& unitNormal, Vector3Double& eastTangentOut,
                                          Vector3Double& northTangentOut) noexcept {
    const Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    Vector3Double eastCandidate = computeCrossProduct(northPoleAxis, unitNormal);
    if (computeVectorLengthSquared(eastCandidate) < 1.0e-12) {
        const Vector3Double fallbackAxis{0.0, 0.0, 1.0};
        eastCandidate = computeCrossProduct(fallbackAxis, unitNormal);
    }
    eastTangentOut = normalizeVector(eastCandidate);
    northTangentOut = normalizeVector(computeCrossProduct(unitNormal, eastTangentOut));
}

} // namespace derivean::world
