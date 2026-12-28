#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::engine::horizonEnvelopePyramid {

// Cancellation-free exact planetary spherical curvature drop R - sqrt(R^2 + d^2) = -d^2 / (R + sqrt(R^2 + d^2))
// (approximating -d^2 / (2R) for d << R) in meters.
[[nodiscard]] inline double computeSphericalCurvatureDropMeters(double horizontalDistanceMeters,
                                                                double planetRadiusMeters) noexcept {
    if (!(horizontalDistanceMeters > 0.0) || !(planetRadiusMeters > 0.0) || !std::isfinite(horizontalDistanceMeters) ||
        !std::isfinite(planetRadiusMeters)) {
        return 0.0;
    }
    const double distanceSquared = horizontalDistanceMeters * horizontalDistanceMeters;
    const double hypotenuseMeters = std::hypot(planetRadiusMeters, horizontalDistanceMeters);
    return -distanceSquared / (planetRadiusMeters + hypotenuseMeters);
}

// Apparent elevation angle in radians from an observer at observerElevationMeters to a distant target at
// targetElevationMeters and horizontalDistanceMeters on a spherical planet of planetRadiusMeters.
[[nodiscard]] inline double evaluateApparentHorizonElevationAngleRadians(double observerElevationMeters,
                                                                         double targetElevationMeters,
                                                                         double horizontalDistanceMeters,
                                                                         double planetRadiusMeters) noexcept {
    if (!(horizontalDistanceMeters > 1.0e-6)) {
        return -1.5707963267948966;
    }
    const double curvedTargetElevationMeters =
        targetElevationMeters + computeSphericalCurvatureDropMeters(horizontalDistanceMeters, planetRadiusMeters);
    return std::atan2(curvedTargetElevationMeters - observerElevationMeters, horizontalDistanceMeters);
}

// Geometric tangent horizon distance sqrt(2 * R * h + h^2) in meters for an observer at observerElevationMeters >= 0.
[[nodiscard]] inline double computeGeometricHorizonDistanceMeters(double observerElevationMeters,
                                                                  double planetRadiusMeters) noexcept {
    if (!(observerElevationMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    return std::sqrt(observerElevationMeters * (2.0 * planetRadiusMeters + observerElevationMeters));
}

} // namespace derivean::engine::horizonEnvelopePyramid
