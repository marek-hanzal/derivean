#pragma once

#include "geometry/type/Frame.hpp"

namespace derivean::geometry {

Vec3 ecefOf(Vec3 direction, double height);
double heightOf(Vec3 ecef);

LatLon latLonOf(Vec3 direction);
Vec3 directionFromLatLon(LatLon place);

// Local up, north and east (first = east, second = north). On a pole east is taken as at longitude 0,
// (0, 1, 0), so the frame is defined everywhere.
SurfaceFrame geographicFrame(Vec3 direction);

Vec3 vectorOf(TangentVector tangent, const SurfaceFrame& frame);
TangentVector tangentOf(Vec3 vector, const SurfaceFrame& frame);
TangentVector reframe(TangentVector tangent, const SurfaceFrame& from, const SurfaceFrame& to);

// Parallel transport of a tangent vector along the shorter great circle from one direction to another.
Vec3 transport(Vec3 vector, Vec3 from, Vec3 to);
TangentVector turned(TangentVector tangent, FrameRotation rotation);

} // namespace derivean::geometry
