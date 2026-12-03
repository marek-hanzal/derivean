#pragma once

#include "geometry/constant/Sphere.hpp"
#include "geometry/type/Vec3.hpp"

#include <cmath>

namespace derivean::sim {

// Local orthonormal tangent frame (East, Up, North) anchored at a unit direction on S².
// Local coordinates (x, y, z) map to:
//   - x along East (+X)
//   - y along Up (+Y, radial altitude above PlanetRadius at the anchor)
//   - z along South (+Z = -North, matching Three.js right-handed Y-up: East × Up = South!)
// Wait: East × Up = South, so right-handed basis (X=East, Y=Up, Z=South) satisfies X × Y = Z!
struct TangentAnchor {
    geometry::Vec3 up{0, 0, 1};      // unit radial normal at anchor (ECEF)
    geometry::Vec3 east{1, 0, 0};    // unit +X tangent (ECEF)
    geometry::Vec3 south{0, -1, 0};  // unit +Z tangent (ECEF, = cross(east, up), det = +1)
    double radius{geometry::PlanetRadius};
};

inline TangentAnchor anchorAt(geometry::Vec3 direction, double radius = geometry::PlanetRadius) {
    const geometry::Vec3 up = normalized(direction);
    // Avoid degeneracy only right at the exact poles (|up.z| >= 0.999999; DREV-034).
    const geometry::Vec3 ref = std::abs(up.z) < 0.999999 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
    const geometry::Vec3 east = normalized(cross(ref, up));
    const geometry::Vec3 south = cross(east, up);   // right-handed: cross(east, up) = south => X × Y = Z
    return {up, east, south, radius};
}

// Exact minimal-arc geodesic parallel transport on S² (DREV-034):
// Rotates `prev.east` by the minimal rotation mapping `prev.up -> nextDir` without any polar singularity
// or 90° yaw jump, maintaining a right-handed orthonormal (east, up, south = cross(east, up)) basis across poles.
inline TangentAnchor transportAnchor(const TangentAnchor& prev, geometry::Vec3 nextDir, double radius = geometry::PlanetRadius) {
    const geometry::Vec3 u0 = normalized(prev.up);
    const geometry::Vec3 u1 = normalized(nextDir);
    const double c = dot(u0, u1);
    if (c > 0.999999999999 || c < -0.999999) {
        const geometry::Vec3 east = normalized(prev.east - u1 * dot(prev.east, u1));
        return {u1, east, cross(east, u1), radius};
    }
    const geometry::Vec3 sum = u0 + u1;
    const geometry::Vec3 transported = prev.east - sum * (dot(prev.east, u1) / (1.0 + c));
    const geometry::Vec3 east = normalized(transported - u1 * dot(transported, u1));
    const geometry::Vec3 south = cross(east, u1);
    return {u1, east, south, radius};
}

// Local tangent-space point (x=east, y=altitude above anchor radius, z=south) → ECEF point in metres.
// Projects radially onto the sphere so (x, z) are geodesic tangent coordinates and y is true radial altitude.
inline geometry::Vec3 localToEcef(const TangentAnchor& anchor, double x, double y, double z) {
    const geometry::Vec3 dir = normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z);
    return dir * (anchor.radius + y);
}

// ECEF point in metres → local tangent-space coordinates (x=east, y=true radial altitude, z=south).
inline geometry::Vec3 ecefToLocal(const TangentAnchor& anchor, geometry::Vec3 ecef) {
    const double r = length(ecef);
    const geometry::Vec3 dir = r > 1e-15 ? ecef * (1.0 / r) : anchor.up;
    const double cosTheta = std::max(0.1, dot(dir, anchor.up));
    const double scale = anchor.radius / cosTheta;
    const geometry::Vec3 projected = dir * scale - anchor.up * anchor.radius;
    return {dot(projected, anchor.east), r - anchor.radius, dot(projected, anchor.south)};
}

// Rotate an ECEF direction or velocity vector into local right-handed (X=east, Y=up, Z=south).
inline geometry::Vec3 ecefVectorToLocal(const TangentAnchor& anchor, geometry::Vec3 v) {
    return {dot(v, anchor.east), dot(v, anchor.up), dot(v, anchor.south)};
}

// Rotate a local right-handed vector (X=east, Y=up, Z=south) into ECEF.
inline geometry::Vec3 localVectorToEcef(const TangentAnchor& anchor, geometry::Vec3 v) {
    return anchor.east * v.x + anchor.up * v.y + anchor.south * v.z;
}

// Exact downward curvature drop (metres, >= 0) of the spherical surface at tangent distance `r`:
// sqrt(R² + r²) - R = r² / (R + sqrt(R² + r²)) ≈ r² / (2R), cancellation-free for small r.
inline double horizonDrop(double horizontalMeters, double radius = geometry::PlanetRadius) {
    const double r2 = horizontalMeters * horizontalMeters;
    return r2 / (radius + std::sqrt(radius * radius + r2));
}

} // namespace derivean::sim
