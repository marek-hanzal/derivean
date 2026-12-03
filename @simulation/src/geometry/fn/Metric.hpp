#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::geometry {

// The angle between two vectors seen from the centre (any lengths) and the great-circle distance on
// the datum sphere between the directions they point to; both stay accurate for tiny and for nearly
// antipodal separations.
double centralAngle(Vec3 a, Vec3 b);
double distanceBetween(Vec3 a, Vec3 b);          // m

// The spherical excess of the geodesic triangle a, b, c (directions of any length), in steradians.
double sphericalExcess(Vec3 a, Vec3 b, Vec3 c);

} // namespace derivean::geometry
