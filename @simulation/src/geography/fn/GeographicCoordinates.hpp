#pragma once

#include "geography/schema/GeographicCoordinatesDegrees.hpp"
#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::sphere {

// Canonical ECEF <-> geographic conversion (East-positive longitude, matching local ENU east = cross(+Y, up)):
// +Y is North Pole (+90 deg lat), +X is Prime Meridian (0 deg lon), -Z is +90 deg East, +Z is -90 deg (90 deg West),
// and -X is +/-180 deg (antimeridian).
GeographicCoordinatesDegrees computeGeographicCoordinatesDegrees(const math::Vector3Double& unitDirection) noexcept;

math::Vector3Double computeDirectionFromGeographicDegrees(double latitudeDegrees, double longitudeDegrees) noexcept;

// Geographic tangents at the query direction, with a fixed basis only at the poles.
void computeGeographicEastNorthTangents(const math::Vector3Double& unitNormal, math::Vector3Double& eastTangent,
                                        math::Vector3Double& northTangent) noexcept;

} // namespace derivean::simulation::sphere
