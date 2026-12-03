// Cohesive S2 night-sky ephemeris solver (~255 lines): computes J2000->ECEF orientation, Standish planets,
// Mallama & Hilton visual magnitudes, periodic/long-period comets, IMO meteor showers, and Moon eclipses in one pass.
#include "astronomy/fn/NightSky.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/constant/NightSky.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Aurora.hpp"
#include "astronomy/fn/Eclipse.hpp"
#include "astronomy/fn/Frame.hpp"
#include "astronomy/fn/Moonlight.hpp"
#include "astronomy/fn/Place.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double Deg = std::numbers::pi / 180.0;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double JulianCenturyDays = 36525.0;

double wrapPi(double rad) {
    rad = std::fmod(rad + std::numbers::pi, TwoPi);
    return rad < 0.0 ? rad + std::numbers::pi : rad - std::numbers::pi;
}

double wrapDeg180(double deg) {
    deg = std::fmod(deg + 180.0, 360.0);
    return deg < 0.0 ? deg + 180.0 : deg - 180.0;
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

uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

double unitRand(uint64_t seed) {
    return double(mix64(seed) >> 11) * (1.0 / 9007199254740992.0);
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
        // Barker's equation for parabolic long-period comet: D + D^3/3 = (k / (sqrt(2) * q^(3/2))) * dt.
        // With y = cbrt(W + sqrt(W^2 + 1)) and D = y - 1/y, we have D + D^3/3 = (2/3) * W, so W = 1.5 * k / (sqrt(2) * q^(3/2)) * dt.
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

void pushCometIfVisible(uint8_t id, const geometry::Vec3& helioPos, const geometry::Vec3& helioVelDir, const geometry::Vec3& earthHelio,
                        double h0, double slopeN, double precession, double rotation, std::vector<CometBody>& out) {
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

} // namespace

NightSkyState nightSkyAt(const Instant& instant, const Sky& sky, geometry::Vec3 observerEcef, double planetRadius, uint64_t seed) {
    NightSkyState state;
    state.meanSunLongitude = sky.meanSunLongitude;

    // J2000 equatorial basis rotated into Earth's ECEF frame through S2's precession and sidereal rotation.
    state.j2000X = normalized(eclipticToEarth(inertialToEcliptic({1, 0, 0}), sky.precession, sky.rotation));
    state.j2000Y = normalized(eclipticToEarth(inertialToEcliptic({0, 1, 0}), sky.precession, sky.rotation));
    state.j2000Z = normalized(eclipticToEarth(inertialToEcliptic({0, 0, 1}), sky.precession, sky.rotation));

    // Earth's heliocentric J2000 ecliptic position in AU (opposite of geocentric Sun vector).
    const geometry::Vec3 earthHelio = inertialToEcliptic(sky.sunInertial) * (-1.0 / AstronomicalUnit);
    // Earth's orbital velocity direction (apex of Earth's way, ~90° ahead of Sun-Earth vector in ecliptic).
    const geometry::Vec3 apexEcl = geometry::normalized({-earthHelio.y, earthHelio.x, 0.0});
    state.earthApex = normalized(eclipticToEarth(apexEcl, sky.precession, sky.rotation));

    // Moon phase, angular radius, sunward direction, and solar/lunar eclipses from S2.
    state.moonSunward = moonSunward(sky);
    state.moonIllumination = moonIllumination(sky, observerEcef);
    state.moonAngularRadius = moonAngularRadius(sky, observerEcef);
    const LunarShadow lunar = lunarShadow(sky, planetRadius);
    state.lunarEclipsePenumbra = std::max(0.0, lunar.penumbralMagnitude);
    state.lunarEclipseUmbra = std::clamp(lunar.umbralCoverage, 0.0, 1.0);
    state.solarEclipseCoverage = std::clamp(sunCoverage(sky, observerEcef), 0.0, 1.0);

    // Current Julian date (TT) from Instant.
    const double jd = instant.epoch + instant.seconds / JulianDay;
    const double T = (jd - J2000) / JulianCenturyDays;

    // 1. Major planets Mercury-Neptune (Standish JPL Keplerian elements + Mallama & Hilton 2018 magnitudes).
    for (size_t i = 0; i < MajorPlanets.size(); ++i) {
        const auto& p = MajorPlanets[i];
        const double L = (p.l0Deg + p.dlDegCy * T) * Deg;
        const double wBar = p.wBarDeg * Deg;
        const double node = p.nodeDeg * Deg;
        const double inc = p.incDeg * Deg;
        const double argP = wBar - node;
        const double M = wrapPi(L - wBar);
        const double E = solveKepler(M, p.e);
        const double xp = p.a * (core::exact::cos(E) - p.e);
        const double yp = p.a * std::sqrt(1.0 - p.e * p.e) * core::exact::sin(E);
        const geometry::Vec3 helio = orbitalToEcliptic(xp, yp, argP, inc, node);
        const geometry::Vec3 geo = helio - earthHelio;
        const double r = length(helio);
        const double delta = length(geo);
        const double cosPhase = std::clamp(dot(helio, geo) / std::max(1e-9, r * delta), -1.0, 1.0);
        const double phaseDeg = core::exact::acos(cosPhase) / Deg;

        state.planets[i] = {
            uint8_t(i),
            normalized(eclipticToEarth(geo, sky.precession, sky.rotation)),
            delta,
            planetMagnitude(uint8_t(i), r, delta, phaseDeg),
            p.bv,
        };
    }

    // 2. Known periodic comets (fixed osculating elements in deep time).
    for (size_t i = 0; i < PeriodicComets.size(); ++i) {
        const auto& c = PeriodicComets[i];
        const double periodDays = c.periodYr * 365.25;
        double dt = std::fmod(jd - c.perihelionJd, periodDays);
        if (dt > periodDays * 0.5) dt -= periodDays;
        if (dt < -periodDays * 0.5) dt += periodDays;
        geometry::Vec3 pos, velDir;
        evalCometOrbit(c.q, c.e, c.incDeg * Deg, c.argPDeg * Deg, c.nodeDeg * Deg, dt, pos, velDir);
        pushCometIfVisible(uint8_t(i), pos, velDir, earthHelio, c.h0, c.slopeN, sky.precession, sky.rotation, state.comets);
    }

    // 3. Statistical long-period comet arrival (one bright visitor every ~3.5 years, deterministic per epoch slot).
    constexpr double LongPeriodSlotDays = 3.5 * 365.25;
    const int64_t slot = int64_t(std::floor((jd - J2000) / LongPeriodSlotDays));
    for (int64_t s = slot - 1; s <= slot + 1; ++s) {
        const uint64_t key = uint64_t(s) * 0xD1B54A32D192ED03ULL + 0x517CC1B727220A95ULL;
        const double tPeri = J2000 + (double(s) + 0.15 + 0.70 * unitRand(key + 1)) * LongPeriodSlotDays;
        const double dt = jd - tPeri;
        if (std::abs(dt) > 260.0) continue;
        const double q = 0.25 + 0.95 * unitRand(key + 2);
        const double inc = core::exact::acos(1.0 - 2.0 * unitRand(key + 3));
        const double argP = TwoPi * unitRand(key + 4);
        const double node = TwoPi * unitRand(key + 5);
        const double h0 = 3.5 + 3.5 * unitRand(key + 6);
        geometry::Vec3 pos, velDir;
        evalCometOrbit(q, 1.0, inc, argP, node, dt, pos, velDir);
        pushCometIfVisible(uint8_t(100 + (uint64_t(s) & 63u)), pos, velDir, earthHelio, h0, 3.6, sky.precession, sky.rotation, state.comets);
    }

    // 4. Annual IMO meteor showers driven by Earth's J2000 solar longitude (meanSunLongitude minus precession).
    const double sunLonDeg = std::fmod((sky.meanSunLongitude - sky.precession) / Deg, 360.0);
    for (size_t i = 0; i < ImoShowers.size(); ++i) {
        const auto& sh = ImoShowers[i];
        const double dLon = std::abs(wrapDeg180(sunLonDeg - sh.peakLonDeg));
        if (dLon > sh.fwhmDeg * 4.5) continue;
        const double activeZhr = sh.zhr * core::exact::exp2(-dLon / sh.fwhmDeg);
        if (activeZhr < 1.0) continue;
        const double ra = sh.radiantRaDeg * Deg;
        const double dec = sh.radiantDecDeg * Deg;
        const geometry::Vec3 j2000Rad{core::exact::cos(dec) * core::exact::cos(ra), core::exact::cos(dec) * core::exact::sin(ra), core::exact::sin(dec)};
        const geometry::Vec3 ecefRad = normalized(eclipticToEarth(inertialToEcliptic(j2000Rad), sky.precession, sky.rotation));
        state.showers.push_back({uint8_t(i), ecefRad, activeZhr, sh.speedKmS, sh.popIndex});
    }

    // 5. OVATION Prime geomagnetic aurora (Newell et al. 2009 coupling + deep-time O2/N2 composition).
    state.aurora = auroraAt(seed, instant, sky, observerEcef);

    return state;
}

} // namespace derivean::astronomy
