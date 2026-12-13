#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/schema/GeographicCoordinatesDegrees.hpp"
#include "math/schema/Vector3Double.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::sphere {

GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(const math::Vector3Double& unitDirection) noexcept {
    constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
    // Near a pole the vertical projection loses a voxel's horizontal offset to rounding.
    const double horizontal = std::hypot(unitDirection.coordinateX, unitDirection.coordinateZ);
    const double latitudeDegrees = std::atan2(unitDirection.coordinateY, horizontal) * radiansToDegrees;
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
