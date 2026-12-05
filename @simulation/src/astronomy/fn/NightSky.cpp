#include "astronomy/fn/NightSky.hpp"
#include "astronomy/fn/NightSkyInternal.hpp"

#include "astronomy/constant/NightSky.hpp"
#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/Aurora.hpp"
#include "astronomy/fn/Eclipse.hpp"
#include "astronomy/fn/Frame.hpp"
#include "astronomy/fn/Moonlight.hpp"
#include "astronomy/fn/Place.hpp"
#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::astronomy {
namespace {

constexpr double Deg = std::numbers::pi / 180.0;
constexpr double TwoPi = 2.0 * std::numbers::pi;
constexpr double JulianCenturyDays = 36525.0;

double wrapDeg180(double deg) {
    deg = std::fmod(deg + 180.0, 360.0);
    return deg < 0.0 ? deg + 180.0 : deg - 180.0;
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

} // namespace

NightSkyState nightSkyAt(const Instant& instant, const Sky& sky, geometry::Vec3 observerEcef, double planetRadius,
                         uint64_t seed, double magneticFieldMicroT, int magneticPolarity, double reversalFactor) {
    NightSkyState state;
    state.meanSunLongitude = sky.meanSunLongitude;

    // J2000 equatorial basis rotated into Earth's ECEF frame through S^2's precession and sidereal rotation.
    state.j2000X = normalized(eclipticToEarth(inertialToEcliptic({1, 0, 0}), sky.precession, sky.rotation));
    state.j2000Y = normalized(eclipticToEarth(inertialToEcliptic({0, 1, 0}), sky.precession, sky.rotation));
    state.j2000Z = normalized(eclipticToEarth(inertialToEcliptic({0, 0, 1}), sky.precession, sky.rotation));

    // Earth's heliocentric J2000 ecliptic position in AU (opposite of geocentric Sun vector).
    const geometry::Vec3 earthHelio = inertialToEcliptic(sky.sunInertial) * (-1.0 / AstronomicalUnit);
    // Earth's orbital velocity direction (apex of Earth's way, ~90 deg ahead of Sun-Earth vector in ecliptic).
    const geometry::Vec3 apexEcl = geometry::normalized({-earthHelio.y, earthHelio.x, 0.0});
    state.earthApex = normalized(eclipticToEarth(apexEcl, sky.precession, sky.rotation));

    // Moon phase, angular radius, sunward direction, and solar/lunar eclipses from S^2.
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

    // 5. OVATION Prime geomagnetic aurora (Newell et al. 2009 coupling + live dipole + deep-time O2/N2).
    state.aurora = auroraAt(seed, instant, sky, observerEcef, magneticFieldMicroT, magneticPolarity, reversalFactor);

    return state;
}

} // namespace derivean::astronomy
