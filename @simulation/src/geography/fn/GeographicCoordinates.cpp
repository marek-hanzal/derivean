#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/schema/GeographicCoordinatesDegrees.hpp"
#include "math/schema/Vector3Double.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::sphere {

void computeGeographicEastNorthTangents(const math::Vector3Double& unitNormal, math::Vector3Double& eastTangent,
                                        math::Vector3Double& northTangent) noexcept {
    const double horizontalLength = std::hypot(unitNormal.coordinateX, unitNormal.coordinateZ);
    if (horizontalLength == 0.0) {
        // Canonical prime-meridian (0 deg, +X) pole basis: east points along -Z (+90E) at both poles.
        eastTangent = {0.0, 0.0, -1.0};
        northTangent = math::normalizeVector(math::computeCrossProduct(unitNormal, eastTangent));
        return;
    }
    eastTangent = {unitNormal.coordinateZ / horizontalLength, 0.0, -unitNormal.coordinateX / horizontalLength};
    northTangent = math::normalizeVector(math::computeCrossProduct(unitNormal, eastTangent));
}

GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(const math::Vector3Double& unitDirection) noexcept {
    constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
    const double clampedY = std::clamp(unitDirection.coordinateY, -1.0, 1.0);
    const double latitudeDegrees = std::asin(clampedY) * radiansToDegrees;
    // East-positive ECEF convention matching local ENU (east = cross(+Y, up)) and the orbital flat map:
    // +X is 0 deg, -Z is +90 deg East, +Z is -90 deg (90 deg West), and -X is +/-180 deg.
    const double eastSineComponent = (unitDirection.coordinateZ == 0.0) ? 0.0 : -unitDirection.coordinateZ;
    double longitudeDegrees = std::atan2(eastSineComponent, unitDirection.coordinateX) * radiansToDegrees;
    if (longitudeDegrees == 0.0) {
        longitudeDegrees = 0.0;
    }
    return GeographicCoordinatesDegrees{latitudeDegrees, longitudeDegrees};
}

math::Vector3Double computeDirectionFromGeographicDegrees(double latitudeDegrees, double longitudeDegrees) noexcept {
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    // Equivalent geographic coordinates must pick the same leaf at an exact panel cut.
    if (std::abs(latitudeDegrees) == 90.) {
        return {0., std::copysign(1., latitudeDegrees), 0.};
    }
    const double latitudeRadians = latitudeDegrees * degreesToRadians;
    const double longitudeRadians = longitudeDegrees * degreesToRadians;
    const double cosineLatitude = std::cos(latitudeRadians);
    const double coordinateZ =
        std::abs(longitudeDegrees) == 180. ? 0. : 0.0 - cosineLatitude * std::sin(longitudeRadians);
    return math::Vector3Double{
        std::abs(longitudeDegrees) == 90. ? 0. : cosineLatitude * std::cos(longitudeRadians),
        std::sin(latitudeRadians),
        coordinateZ,
    };
}

} // namespace derivean::simulation::sphere
