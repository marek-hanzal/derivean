#pragma once

#include "geometry/constant/Sphere.hpp"
#include "geometry/type/Vec3.hpp"

namespace derivean::geometry {

// Local orthonormal tangent frame (East, Up, South) anchored at a unit direction on S².
// Local coordinates (x, y, z) map to:
//   - x along East (+X)
//   - y along Up (+Y, radial altitude above PlanetRadius at the anchor)
//   - z along South (+Z = -North, right-handed Y-up: East × Up = South, X × Y = Z)
struct TangentAnchor {
    Vec3 up{0, 0, 1};      // unit radial normal at anchor (ECEF)
    Vec3 east{1, 0, 0};    // unit +X tangent (ECEF)
    Vec3 south{0, -1, 0};  // unit +Z tangent (ECEF, = cross(east, up), det = +1)
    double radius{PlanetRadius};
};

} // namespace derivean::geometry
