#include "astronomy/fn/Place.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/Sky.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double Turn = 2 * std::numbers::pi;

double turns(double angle) {
    const double t = angle / Turn - std::floor(angle / Turn);
    return t >= 1.0 ? 0.0 : t;
}

// Longitude in the Earth frame.
double longitudeOf(geometry::Vec3 v) { return core::exact::atan2(v.y, v.x); }

} // namespace

geometry::Vec3 sunDirection(const Sky& sky) { return normalized(sky.sun); }

geometry::Vec3 moonDirection(const Sky& sky, geometry::Vec3 observer) { return normalized(sky.moon - observer); }

double sunElevation(const Sky& sky, geometry::Vec3 up) { return core::exact::asin(std::clamp(dot(up, sunDirection(sky)), -1.0, 1.0)); }

double moonElevation(const Sky& sky, geometry::Vec3 observer) {
    return core::exact::asin(std::clamp(dot(normalized(observer), moonDirection(sky, observer)), -1.0, 1.0));
}

double sunDeclination(const Sky& sky) { return core::exact::asin(std::clamp(sunDirection(sky).z, -1.0, 1.0)); }

double sunAngularRadius(const Sky& sky) { return core::exact::asin(SunRadius / length(sky.sun)); }

double moonAngularRadius(const Sky& sky, geometry::Vec3 observer) { return core::exact::asin(MoonRadius / length(sky.moon - observer)); }

// The hour angle is how far west of the meridian the Sun stands.
double solarTime(const Sky& sky, geometry::Vec3 up) { return 24 * turns(longitudeOf(up) - longitudeOf(sky.sun) + std::numbers::pi); }

double meanSolarTime(const Sky& sky, geometry::Vec3 up) {
    // The mean Sun moves evenly along the equator of date at the mean longitude.
    return 24 * turns(longitudeOf(up) - (sky.meanSunLongitude - sky.rotation) + std::numbers::pi);
}

double equationOfTime(const Sky& sky) {
    const double rightAscension = longitudeOf(sky.sun) + sky.rotation;
    return std::remainder(sky.meanSunLongitude - rightAscension, Turn) / Turn * JulianDay;
}

double irradiance(const Sky& sky) {
    const double distance = length(sky.sun);
    return sky.deep.luminosity / (4 * std::numbers::pi * distance * distance);
}

double insolation(const Sky& sky, geometry::Vec3 up) { return irradiance(sky) * std::max(0.0, dot(up, sunDirection(sky))); }

double dailyMeanInsolation(const Sky& sky, geometry::Vec3 up) {
    // The Sun's height over the day is sin φ sin δ + cos φ cos δ cos h at hour angle h.
    // cos φ from the equatorial components keeps its precision near the poles.
    const double sinDeclination = sunDirection(sky).z, sinLatitude = up.z;
    const double cosDeclination = std::sqrt(std::max(0.0, 1 - sinDeclination * sinDeclination));
    const double alongX = up.x * up.x, alongY = up.y * up.y;
    const double cosLatitude = std::sqrt(alongX + alongY);
    const double steady = sinLatitude * sinDeclination, swing = cosLatitude * cosDeclination;
    // cos h₀ = −steady / swing, clamped: at or past the polar circle the Sun stays up or down.
    if (steady >= swing) return irradiance(sky) * steady;
    if (steady <= -swing) return 0;
    const double halfDay = core::exact::acos(-steady / swing);
    const double cosHalfDay = steady / swing;
    const double sinHalfDay = std::sqrt(std::max(0.0, 1 - cosHalfDay * cosHalfDay));
    // Each product its own statement (docs/windows.md, Determinism).
    const double lit = halfDay * steady;
    const double turning = swing * sinHalfDay;
    return irradiance(sky) / std::numbers::pi * (lit + turning);
}

} // namespace derivean::astronomy
