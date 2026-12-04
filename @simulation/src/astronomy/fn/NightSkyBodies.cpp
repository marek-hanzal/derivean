#include "astronomy/fn/NightSkyInternal.hpp"

#include "astronomy/fn/Frame.hpp"
#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double TwoPi = 2.0 * std::numbers::pi;

} // namespace

double wrapPi(double rad) {
    rad = std::fmod(rad + std::numbers::pi, TwoPi);
    return rad < 0.0 ? rad + std::numbers::pi : rad - std::numbers::pi;
}

double solveKepler(double meanAnomaly, double e) {
    double E = meanAnomaly + e * core::exact::sin(meanAnomaly);
    for (int i = 0; i < 8; ++i) {
        const double f = E - e * core::exact::sin(E) - meanAnomaly;
        const double fp = 1.0 - e * core::exact::cos(E);
        const double d = f / std::max(fp, 1e-8);
        E -= d;
        if (std::abs(d) < 1e-11) break;
    }
    return E;
}

// Rotates an orbital-plane vector (x', y', 0) into J2000 heliocentric ecliptic coordinates.
geometry::Vec3 orbitalToEcliptic(double xp, double yp, double argP, double inc, double node) {
    const double cw = core::exact::cos(argP), sw = core::exact::sin(argP);
    const double ci = core::exact::cos(inc), si = core::exact::sin(inc);
    const double co = core::exact::cos(node), so = core::exact::sin(node);
    const double x = (cw * co - sw * so * ci) * xp + (-sw * co - cw * so * ci) * yp;
    const double y = (cw * so + sw * co * ci) * xp + (-sw * so + cw * co * ci) * yp;
    const double z = (sw * si) * xp + (cw * si) * yp;
    return {x, y, z};
}

// Mallama & Hilton (2018) apparent visual magnitude V for major planets (r, delta in AU; phaseDeg in [0, 180]).
double planetMagnitude(uint8_t id, double r, double delta, double phaseDeg) {
    const double base = 5.0 * core::exact::log10(std::max(1e-6, r * delta));
    const double a = std::clamp(phaseDeg, 0.0, 179.0);
    const double a2 = a * a, a3 = a2 * a;
    switch (id) {
        case 0: // Mercury (Mallama & Hilton 2018, Table 2)
            return base - 0.613 + 6.3280e-2 * a - 1.6336e-3 * a2 + 3.3644e-5 * a3
                   - 3.4265e-7 * a2 * a2 + 1.6893e-9 * a3 * a2 - 3.0334e-12 * a3 * a3;
        case 1: // Venus (Mallama & Hilton 2018, Table 2)
            if (a < 163.7) {
                return base - 4.384 - 1.044e-3 * a + 3.687e-4 * a2 - 2.814e-6 * a3 + 8.938e-9 * a2 * a2;
            }
            return base + 236.05828 - 2.81914 * a + 8.39034e-3 * a2;
        case 2: // Mars
            return base - 1.601 + 2.267e-2 * a - 1.302e-4 * a2;
        case 3: // Jupiter
            return base - 9.395 - 3.7e-4 * a + 6.16e-4 * a2;
        case 4: // Saturn (mean ring illumination approximation)
            return base - 8.914 + 2.446e-2 * a + 2.672e-4 * a2 - 0.35;
        case 5: // Uranus
            return base - 7.110 + 6.587e-3 * a + 1.045e-4 * a2;
        default: // Neptune
            return base - 7.00 + 7.944e-3 * a + 9.617e-5 * a2;
    }
}

// Evaluates a parabolic/near-parabolic comet using Barker's equation when e >= 0.999, or elliptic Kepler otherwise.
void evalCometOrbit(double q, double e, double inc, double argP, double node, double dtDays,
                    geometry::Vec3& helioPos, geometry::Vec3& helioVelDir) {
    constexpr double kGauss = 0.01720209895; // AU^(3/2) / day
    double xp = 0.0, yp = 0.0, vx = 0.0, vy = 0.0;
    if (e < 0.995) {
        const double a = q / (1.0 - e);
        const double n = kGauss / core::exact::pow(a, 1.5);
        const double M = wrapPi(n * dtDays);
        const double E = solveKepler(M, e);
        const double sE = core::exact::sin(E), cE = core::exact::cos(E);
        const double b = std::sqrt(1.0 - e * e);
        xp = a * (cE - e);
        yp = a * b * sE;
        vx = -sE;
        vy = b * cE;
    } else {
        const double W = (1.5 * kGauss / std::sqrt(2.0)) * dtDays / core::exact::pow(q, 1.5);
        const double y = core::exact::cbrt(W + std::sqrt(W * W + 1.0));
        const double D = y - 1.0 / y;
        xp = q * (1.0 - D * D);
        yp = 2.0 * q * D;
        vx = -D;
        vy = 1.0;
    }
    helioPos = orbitalToEcliptic(xp, yp, argP, inc, node);
    helioVelDir = normalized(orbitalToEcliptic(vx, vy, argP, inc, node));
}

void pushCometIfVisible(uint8_t id, const geometry::Vec3& helioPos, const geometry::Vec3& helioVelDir,
                        const geometry::Vec3& earthHelio, double h0, double slopeN,
                        double precession, double rotation, std::vector<CometBody>& out) {
    const double r = length(helioPos);
    const geometry::Vec3 geo = helioPos - earthHelio;
    const double delta = length(geo);
    if (r < 0.05 || delta < 0.01 || r > 4.2) return;

    const double mag = h0 + 5.0 * core::exact::log10(delta) + 2.5 * slopeN * core::exact::log10(r);
    if (mag > 8.2) return;

    const geometry::Vec3 antiSolar = normalized(helioPos);
    // Ion tail streams radially away from the Sun; dust tail lags behind the comet's orbital motion.
    const geometry::Vec3 dustEcl = normalized(antiSolar * 0.72 - helioVelDir * 0.68);
    const double tailAu = std::clamp(0.18 / (r * r), 0.01, 0.55);
    const double tailRad = std::clamp(core::exact::atan(tailAu / delta) * std::clamp((8.5 - mag) / 4.5, 0.25, 1.6), 0.008, 0.22);

    out.push_back({
        id,
        normalized(eclipticToEarth(geo, precession, rotation)),
        normalized(eclipticToEarth(antiSolar, precession, rotation)),
        normalized(eclipticToEarth(dustEcl, precession, rotation)),
        mag,
        tailRad,
    });
}

} // namespace derivean::astronomy
