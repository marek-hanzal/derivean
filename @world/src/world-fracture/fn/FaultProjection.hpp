#pragma once
#include "world-fracture/fn/FaultSection.hpp"
#include "world-grid/fn/Panel.hpp"

#include <array>
#include <cmath>
#include <optional>

namespace derivean::world {

// Invert the survey's radial projection of the tangent plane through the marker.
// The point supplies a ray only. The probe's own column supplies the signed depth.
// Return a point in the same Cartesian axes as faultGeometry and faultClearance.
[[nodiscard]] inline std::optional<Vector3Double> faultTangentPointMeters(const FaultSection& section,
                                                                          Vector3Double pointMeters,
                                                                          double depthBelowSurfaceMeters) {
    const auto& frame = section.frame;
    const auto up = frame.axes[2];
    const double radiusMeters = computeDotProduct(frame.originMeters, up);
    const double outwardMeters = computeDotProduct(pointMeters, up);
    const double squaredLength = computeVectorLengthSquared(pointMeters);
    if (!validFaultSection(section) || !std::isfinite(depthBelowSurfaceMeters) || !std::isnormal(squaredLength) ||
        !std::isnormal(computeVectorLengthSquared(frame.originMeters)) || !(radiusMeters > 0.) ||
        computeVectorLength(computeCrossProduct(frame.originMeters, up)) > projectionRoundoff * radiusMeters ||
        !(outwardMeters > projectionRoundoff * std::sqrt(squaredLength))) {
        return {};
    }
    const auto surface = scaleVector(pointMeters, radiusMeters / outwardMeters);
    const auto point = subtractVectors(surface, scaleVector(up, depthBelowSurfaceMeters));
    if (!std::isfinite(computeVectorLengthSquared(point))) {
        return {};
    }
    return point;
}

// Vertical slip changes the local top depth, never its ray. Remove the height
// in the tangent frame before normalizing the two ends of the displaced edge.
[[nodiscard]] inline std::optional<std::array<Vector3Double, 2>> faultWallTopDirections(const MaterialFrame& frame,
                                                                                        const FaultWall& wall) {
    std::array directions{wall.topStartMeters, wall.topEndMeters};
    const auto up = frame.axes[2];
    for (auto& direction : directions) {
        const double heightMeters = computeDotProduct(subtractVectors(direction, frame.originMeters), up);
        const auto surface = subtractVectors(direction, scaleVector(up, heightMeters));
        if (!std::isnormal(computeVectorLengthSquared(surface))) {
            return {};
        }
        direction = normalizeVector(surface);
    }
    return directions;
}

} // namespace derivean::world
