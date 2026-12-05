#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/NightSky.hpp"
#include "astronomy/fn/Sky.hpp"
#include "geometry/constant/Sphere.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>

namespace {

using namespace derivean;
using namespace derivean::astronomy;

void require(bool ok, const char* message) {
    if (!ok) {
        std::cerr << "FAIL [NightSky]: " << message << '\n';
        std::exit(1);
    }
}

void checkUnit(geometry::Vec3 v, const char* name) {
    const double len = length(v);
    require(std::isfinite(len) && std::abs(len - 1.0) < 1e-6, name);
}

} // namespace

void testNightSky() {
    const geometry::Vec3 observer{geometry::PlanetRadius, 0.0, 0.0};

    // 1. J2000 instant: orthonormal J2000 basis, planet directions and Mallama & Hilton magnitudes.
    const Instant j2000{J2000, 0.0, PresentAge};
    const Sky sky0 = skyAt(j2000);
    const NightSkyState ns0 = nightSkyAt(j2000, sky0, observer, geometry::PlanetRadius);

    checkUnit(ns0.j2000X, "j2000X unit");
    checkUnit(ns0.j2000Y, "j2000Y unit");
    checkUnit(ns0.j2000Z, "j2000Z unit");
    require(std::abs(dot(ns0.j2000X, ns0.j2000Y)) < 1e-9, "j2000X perp j2000Y");
    require(std::abs(dot(ns0.j2000X, ns0.j2000Z)) < 1e-9, "j2000X perp j2000Z");
    require(std::abs(dot(ns0.j2000Y, ns0.j2000Z)) < 1e-9, "j2000Y perp j2000Z");
    require(ns0.j2000Z.z > 0.999, "at J2000, north celestial pole aligns with Earth spin axis (+Z)");

    for (const auto& p : ns0.planets) {
        checkUnit(p.dir, "planet direction unit");
        require(p.distanceAu > 0.2 && p.distanceAu < 35.0, "planet distance reasonable");
        require(std::isfinite(p.magnitude), "planet magnitude finite");
    }
    // Venus is always very bright (-4.9..-3.5), Jupiter (-3.0..-1.5), Neptune faint (~7.6..8.1).
    require(ns0.planets[1].magnitude > -5.0 && ns0.planets[1].magnitude < -3.3, "Venus magnitude physical");
    require(ns0.planets[3].magnitude > -3.1 && ns0.planets[3].magnitude < -1.4, "Jupiter magnitude physical");
    require(ns0.planets[6].magnitude > 7.4 && ns0.planets[6].magnitude < 8.3, "Neptune magnitude physical");

    // 2. Axial precession shifts the J2000 pole star by ~46.9° over half a precession cycle (~12 886 yr).
    const Instant halfPrec{J2000, 12886.0 * JulianYear, PresentAge};
    const Sky skyHalf = skyAt(halfPrec);
    const NightSkyState nsHalf = nightSkyAt(halfPrec, skyHalf, observer, geometry::PlanetRadius);
    const double poleTiltDeg = std::acos(std::clamp(nsHalf.j2000Z.z, -1.0, 1.0)) * 180.0 / std::numbers::pi;
    require(poleTiltDeg > 44.0 && poleTiltDeg < 48.0, "precession shifts J2000 NCP by ~2*obliquity over 12.9 kyr");

    // 3. IMO Perseids peak around August 12 (solar longitude ~140 deg) and vanish in January.
    const Instant aug12{J2000 + 224.0, 0.0, PresentAge}; // ~Aug 12, 2000
    const Sky skyAug = skyAt(aug12);
    const NightSkyState nsAug = nightSkyAt(aug12, skyAug, observer, geometry::PlanetRadius);
    bool foundPerseids = false;
    for (const auto& sh : nsAug.showers) {
        if (sh.id == 4 && sh.zhr > 50.0) {
            foundPerseids = true;
            checkUnit(sh.radiantDir, "Perseids radiant unit");
        }
    }
    require(foundPerseids, "Perseids active near August 12 with high ZHR");

    // 4. Periodic comet 1P/Halley near its 1986 perihelion is visible with anti-solar ion tail.
    const Instant halley1986{2446471.0, 0.0, PresentAge};
    const Sky skyHalley = skyAt(halley1986);
    const NightSkyState nsHalley = nightSkyAt(halley1986, skyHalley, observer, geometry::PlanetRadius);
    bool foundHalley = false;
    for (const auto& c : nsHalley.comets) {
        if (c.id == 0) {
            foundHalley = true;
            checkUnit(c.dir, "Halley dir unit");
            checkUnit(c.ionTailDir, "Halley ion tail unit");
            checkUnit(c.dustTailDir, "Halley dust tail unit");
            require(c.magnitude < 6.0, "Halley bright near 1986 perihelion");
            // Ion tail points away from the Sun (anti-parallel to geocentric Sun dir when comet near Sun-Earth line).
            require(length(cross(c.ionTailDir, c.dustTailDir)) > 0.05, "dust tail curves away from ion tail");
        }
    }
    require(foundHalley, "1P/Halley visible near 1986 perihelion");

    // 5. OVATION Prime aurora: unit dipole, valid Newell coupling & Kp, anoxic Archean vs oxygenated Present O2 share.
    checkUnit(ns0.aurora.dipoleNorthEcef, "aurora dipole unit");
    require(ns0.aurora.newellCoupling >= 0.0 && ns0.aurora.kp >= 0.0 && ns0.aurora.kp <= 9.0, "aurora Kp & Newell coupling valid");
    require(ns0.aurora.oxygenShare > 0.9, "Present 4.54 Ga atmosphere is oxygenated (green/red O aurora)");

    const Instant archean{J2000, 0.0, 1.2e9};
    const Sky skyArch = skyAt(archean);
    const NightSkyState nsArch = nightSkyAt(archean, skyArch, observer, geometry::PlanetRadius, 42);
    require(nsArch.aurora.oxygenShare < 0.12 && nsArch.aurora.nitrogenShare > 0.85, "Archean 1.2 Ga atmosphere is anoxic (blue-violet N2 aurora)");

    // Auroral oval overhead intensity at 65° geomagnetic latitude must exceed magnetic equator.
    const geometry::Vec3 dipole = ns0.aurora.dipoleNorthEcef;
    const geometry::Vec3 perp = normalized(cross(dipole, std::abs(dipole.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0}));
    const geometry::Vec3 ovalObs = (dipole * std::sin(ns0.aurora.ovalLatRad) + perp * std::cos(ns0.aurora.ovalLatRad)) * geometry::PlanetRadius;
    const geometry::Vec3 eqObs = perp * geometry::PlanetRadius;
    const NightSkyState nsOval = nightSkyAt(j2000, sky0, ovalObs, geometry::PlanetRadius, 42);
    const NightSkyState nsEq = nightSkyAt(j2000, sky0, eqObs, geometry::PlanetRadius, 42);
    require(nsOval.aurora.localIntensity > nsEq.aurora.localIntensity * 5.0, "aurora peaks inside magnetic oval");

    // 6. Live geodynamo dipole coupling (P1-5): colat ∝ B^(-1/6), polarity flip, reversal widening, dead dynamo = 0.
    const NightSkyState nsStrong = nightSkyAt(j2000, sky0, observer, geometry::PlanetRadius, 42, 60.0, 1, 0.0);
    const NightSkyState nsWeak = nightSkyAt(j2000, sky0, observer, geometry::PlanetRadius, 42, 7.5, 1, 0.0);
    const double halfPi = 0.5 * std::numbers::pi;
    const double colatStrong = halfPi - nsStrong.aurora.ovalLatRad;
    const double colatBase = halfPi - ns0.aurora.ovalLatRad;
    const double colatWeak = halfPi - nsWeak.aurora.ovalLatRad;
    require(colatStrong < colatBase && colatBase < colatWeak,
            "stronger dipole contracts auroral oval poleward; weaker dipole expands equatorward");
    const double expectedWeakRatio = std::pow(7.5 / 30.0, -1.0 / 6.0);
    require(std::abs((colatWeak / colatBase) - expectedWeakRatio) < 1.0e-3,
            "auroral oval colatitude obeys B^(-1/6) dipole scaling");

    const NightSkyState nsFlipped = nightSkyAt(j2000, sky0, observer, geometry::PlanetRadius, 42, 30.0, -1, 0.0);
    require(dot(nsFlipped.aurora.dipoleNorthEcef, ns0.aurora.dipoleNorthEcef) < -0.999999,
            "magnetic polarity reversal flips dipoleNorthEcef to opposite hemisphere");

    const NightSkyState nsReversal = nightSkyAt(j2000, sky0, observer, geometry::PlanetRadius, 42, 8.0, 1, 0.85);
    require(nsReversal.aurora.ovalWidthRad > ns0.aurora.ovalWidthRad * 1.4 &&
            nsReversal.aurora.ovalLatRad < ns0.aurora.ovalLatRad &&
            nsReversal.aurora.intensity > ns0.aurora.intensity * 1.2,
            "low-dipole reversal window widens oval equatorward and enhances auroral precipitation");

    const NightSkyState nsDead = nightSkyAt(j2000, sky0, ovalObs, geometry::PlanetRadius, 42, 0.0, 1, 0.0);
    require(nsDead.aurora.intensity == 0.0 && nsDead.aurora.localIntensity == 0.0,
            "dead core dynamo produces zero dipolar aurora");

    std::cout << "PASS [NightSky]: J2000 frame, 7 Standish planets, 12.9 kyr precession ("
              << poleTiltDeg << " deg), IMO Perseids, 1P/Halley tails, OVATION aurora (Kp=" << ns0.aurora.kp
              << ", colat30=" << (colatBase * 180.0 / std::numbers::pi) << " deg)\n";
}
