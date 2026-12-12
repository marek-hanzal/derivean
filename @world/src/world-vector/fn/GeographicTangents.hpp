#pragma once

#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::world {

// Geographic tangents at the query direction, with a fixed basis only at the poles.
inline void computeGeographicEastNorthTangents(const Vector3Double& unitNormal, Vector3Double& eastTangent,
                                               Vector3Double& northTangent) noexcept {
    const double horizontalLength = std::hypot(unitNormal.coordinateX, unitNormal.coordinateZ);
    if (horizontalLength == 0.0) {
        // Canonical prime-meridian (0 deg, +X) pole basis: east points along -Z (+90E) at both poles.
        eastTangent = {0.0, 0.0, -1.0};
        northTangent = normalizeVector(computeCrossProduct(unitNormal, eastTangent));
        return;
    }
    eastTangent = {unitNormal.coordinateZ / horizontalLength, 0.0, -unitNormal.coordinateX / horizontalLength};
    northTangent = normalizeVector(computeCrossProduct(unitNormal, eastTangent));
}

} // namespace derivean::world
