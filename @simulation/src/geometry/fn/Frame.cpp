#include "geometry/fn/Frame.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::geometry {

Vec3 ecefOf(Vec3 direction, double height) { return normalized(direction) * (PlanetRadius + height); }

double heightOf(Vec3 ecef) { return length(ecef) - PlanetRadius; }

LatLon latLonOf(Vec3 d) { return {core::exact::atan2(d.z, core::exact::hypot(d.x, d.y)), core::exact::atan2(d.y, d.x)}; }

Vec3 directionFromLatLon(LatLon place) {
    const double c = core::exact::cos(place.latitude);
    return {c * core::exact::cos(place.longitude), c * core::exact::sin(place.longitude), core::exact::sin(place.latitude)};
}

SurfaceFrame geographicFrame(Vec3 direction) {
    const Vec3 up = normalized(direction);
    const Vec3 toward = cross(Vec3{0, 0, 1}, up);
    const double size = length(toward);
    const Vec3 east = size > 1e-15 ? toward * (1 / size) : Vec3{0, 1, 0};
    return {east, cross(up, east), up};
}

Vec3 vectorOf(TangentVector t, const SurfaceFrame& frame) { return frame.first * t.first + frame.second * t.second; }

TangentVector tangentOf(Vec3 vector, const SurfaceFrame& frame) { return {dot(vector, frame.first), dot(vector, frame.second)}; }

TangentVector reframe(TangentVector tangent, const SurfaceFrame& from, const SurfaceFrame& to) {
    return tangentOf(vectorOf(tangent, from), to);
}

namespace {

Vec3 axisAcross(Vec3 d) {
    const double ax = std::abs(d.x), ay = std::abs(d.y), az = std::abs(d.z);
    const Vec3 least = ax <= ay && ax <= az ? Vec3{1, 0, 0} : ay <= az ? Vec3{0, 1, 0} : Vec3{0, 0, 1};
    return normalized(cross(d, least));
}

} // namespace

Vec3 transport(Vec3 vector, Vec3 from, Vec3 to) {
    const Vec3 a = normalized(from), b = normalized(to);
    const double cosine = dot(a, b);
    if (cosine >= 0) {
        const Vec3 sum = a + b;
        return vector - sum * (dot(sum, vector) / (1 + cosine)) + b * (2 * dot(a, vector));
    }
    const Vec3 sum = a + b;
    int exponent = 0;
    std::frexp(std::max({std::abs(sum.x), std::abs(sum.y), std::abs(sum.z)}), &exponent);
    const Vec3 normal = cross(a, {std::ldexp(sum.x, -exponent), std::ldexp(sum.y, -exponent), std::ldexp(sum.z, -exponent)});
    const double scaled = length(normal);
    const double sine = std::ldexp(scaled, exponent);
    const Vec3 axis = scaled > 0 ? normal * (1 / scaled) : axisAcross(a - b);
    return vector * cosine + cross(axis, vector) * sine + axis * (dot(axis, vector) * (1 - cosine));
}

TangentVector turned(TangentVector t, FrameRotation r) {
    return {r.cosine * t.first - r.sine * t.second, r.sine * t.first + r.cosine * t.second};
}

} // namespace derivean::geometry
