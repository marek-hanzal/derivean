#include "astronomy/fn/Tide.hpp"

#include "astronomy/constant/Sky.hpp"

#include <cmath>
#include <stdexcept>

namespace derivean::astronomy {
namespace {

double bodyPotential(double gm, geometry::Vec3 body, geometry::Vec3 observer) {
    const double distance = length(body), radius = length(observer);
    const double c = dot(body, observer) / (distance * radius), ratio = radius / distance;
    const double second = (3 * c * c - 1) / 2, third = (5 * c * c * c - 3 * c) / 2;
    return gm / distance * ratio * ratio * (second + ratio * third);
}

double bodyPotentialMean(double gm, geometry::Vec3 body, const WetTideMoments& m) {
    const double distance = length(body);
    if (distance <= 0.0 || m.wetArea <= 0.0 || m.radius <= 0.0) return 0.0;
    const double invD = 1.0 / distance;
    const double b[3]{body.x * invD, body.y * invD, body.z * invD};
    const double ratio = m.radius * invD;
    double c1 = 0.0, c2 = 0.0, c3 = 0.0;
    for (int p = 0; p < 3; ++p) {
        c1 += b[p] * m.m1[p];
        for (int q = 0; q < 3; ++q) {
            const double bpq = b[p] * b[q];
            c2 += bpq * m.m2[p][q];
            for (int r = 0; r < 3; ++r) {
                c3 += bpq * b[r] * m.m3[p][q][r];
            }
        }
    }
    const double second = (3.0 * c2 - 1.0) * 0.5;
    const double third = (5.0 * c3 - 3.0 * c1) * 0.5;
    return (gm * invD) * ratio * ratio * (second + ratio * third);
}

} // namespace

double tidePotential(const Sky& sky, geometry::Vec3 observer) {
    return bodyPotential(MoonGM, sky.moon, observer) + bodyPotential(SunGM, sky.sun, observer);
}

double equilibriumTide(const Sky& sky, geometry::Vec3 observer) {
    const double radius = length(observer);
    return tidePotential(sky, observer) * radius * radius / EarthGM;
}

double wetTideMean(const Sky& sky, const WetTideMoments& m) {
    if (m.wetArea <= 0.0 || m.radius <= 0.0) return 0.0;
    const double potMean = bodyPotentialMean(MoonGM, sky.moon, m) + bodyPotentialMean(SunGM, sky.sun, m);
    return potMean * m.radius * m.radius / EarthGM;
}

void wetTide(const Sky& sky, std::span<const geometry::Vec3> wet, std::span<const double> areas, std::span<double> heights) {
    if (wet.size() != areas.size() || wet.size() != heights.size()) throw std::invalid_argument("wetTide: wet, areas and heights differ in size");
    double volume = 0, area = 0;
    for (std::size_t i = 0; i < wet.size(); ++i) {
        heights[i] = equilibriumTide(sky, wet[i]);
        volume += heights[i] * areas[i];
        area += areas[i];
    }
    const double level = area > 0 ? volume / area : 0;
    for (double& height : heights) height -= level;
}

} // namespace derivean::astronomy
