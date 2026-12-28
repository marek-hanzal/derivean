#pragma once

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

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

// Cancellation-free gnomonic spherical projection matching VolumetricTerrain.vert.slang and
// SurfaceHeightfieldVertex.slang (projectElevatedRoof): P = (R + h) * (x, R, z) / sqrt(R^2 + x^2 + z^2) - (0, R, 0).
[[nodiscard]] inline glm::dvec3 projectChartPointGnomonicSphereMeters(double chartEastMeters, double elevationMeters,
                                                                      double chartSouthMeters,
                                                                      double planetRadiusMeters) noexcept {
    if (!(planetRadiusMeters > 0.0) || !std::isfinite(planetRadiusMeters)) {
        return glm::dvec3{chartEastMeters, elevationMeters, chartSouthMeters};
    }
    const double scaledEast = chartEastMeters / planetRadiusMeters;
    const double scaledSouth = chartSouthMeters / planetRadiusMeters;
    const double squaredOffset = scaledEast * scaledEast + scaledSouth * scaledSouth;
    const double lengthFactor = std::sqrt(1.0 + squaredOffset);
    const double inverseLengthFactor = 1.0 / lengthFactor;
    const double radialDropFactor = squaredOffset * inverseLengthFactor / (1.0 + lengthFactor);
    return glm::dvec3{
        (chartEastMeters + scaledEast * elevationMeters) * inverseLengthFactor,
        elevationMeters - (planetRadiusMeters + elevationMeters) * radialDropFactor,
        (chartSouthMeters + scaledSouth * elevationMeters) * inverseLengthFactor,
    };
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
