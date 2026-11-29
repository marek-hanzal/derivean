// Cohesive deep-time planetary impact cratering & oblique morphology physics (~813 lines):
// Neukum & Ivanov (1994) bombardment chronology, Chyba et al. (1993) atmospheric airburst breakup,
// Holsapple (1993) / Melosh (1989) / Grieve & Cintala (1992) crater scaling,
// Schultz & Gault (1990) / Elbeshausen et al. (2013) oblique ellipticity & butterfly ejecta,
// Poncelet (1839) / Allen et al. (1957) / Pierazzo & Melosh (2000) stopping penetration & surviving projectile mass,
// Carslaw & Jaeger (1959) cooling melt heat, conservative IcoGrid excavation, and continental-drift tracking.
#include "sphere/fn/Impacts.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double kTntJPerKt = 4.184e12;       // J per kiloton TNT
constexpr double kAtmoScaleH = 8000.0;        // m exponential atmospheric scale height
constexpr double kDragCd = 2.0;               // hypersonic blunt-body drag coefficient
constexpr double kGeoWindowYr = 10.0 * Myr;   // fixed 10 Myr deep-time bombardment cadence window
constexpr double kSecondsPerYear = 365.2422 * 86400.0;
constexpr double kRockThermalDiff = 1.0e-6;   // m^2/s silicate thermal diffusivity (Carslaw & Jaeger 1959)
constexpr double kTargetStrengthPa = 5.0e7;   // 50 MPa competent rock Poncelet resistance
constexpr size_t kMaxPreservedCraters = 96;

double unitHash(uint64_t h) {
    const uint64_t m = scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

double smooth01(double e0, double e1, double x) {
    if (e1 == e0) return x >= e1 ? 1.0 : 0.0;
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

double dSmooth01(double e0, double e1, double x) {
    if (e1 == e0) return 0.0;
    const double t = (x - e0) / (e1 - e0);
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 6.0 * t * (1.0 - t) / (e1 - e0);
}

Vec3 randomSphereDir(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * exact::cos(phi), r * exact::sin(phi), z};
}

Vec3 randomTangentDir(Vec3 u, uint64_t key) {
    const Vec3 ref = std::abs(u.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    const Vec3 t1 = normalized(cross(ref, u));
    const Vec3 t2 = cross(u, t1);
    const double az = 2.0 * std::numbers::pi * unitHash(key ^ 0x303ULL);
    return normalized(t1 * exact::cos(az) + t2 * exact::sin(az));
}

Vec3 projectTangent(Vec3 v, Vec3 u) {
    const Vec3 t = v - u * dot(v, u);
    const double l = length(t);
    return l > 1e-12 ? (t * (1.0 / l)) : Vec3{};
}

double impactorDensity(ImpactorKind kind) {
    switch (kind) {
        case ImpactorKind::Iron:  return 7800.0;
        case ImpactorKind::Comet: return 1000.0;
        case ImpactorKind::Stony:
        default:                  return 3000.0;
    }
}

double impactorStrengthPa(ImpactorKind kind) {
    switch (kind) {
        case ImpactorKind::Iron:  return 1.0e8;  // 100 MPa metallic iron-nickel
        case ImpactorKind::Comet: return 1.5e5;  // 0.15 MPa porous icy nucleus
        case ImpactorKind::Stony:
        default:                  return 3.0e6;  // 3 MPa fractured chondrite
    }
}

// Finds the continental CrustBlock containing `u` (if any) and returns (blockId, rest-frame localDir, rest-frame localTangent).
struct BlockAttach {
    int32_t blockId{-1};
    Vec3 localDir;
    Vec3 localTangent;
};

BlockAttach attachToBlock(const SpherePlanet& planet, Vec3 u, Vec3 tang) {
    if (!planet.tectonics.nucleated) return {-1, u, tang};
    int32_t bestId = -1;
    double bestSd = 0.0;
    Vec3 bestLocal = u;
    Vec3 bestTang = tang;
    for (const CrustBlock& blk : planet.tectonics.blocks) {
        const Vec3 wc = mulMat(blk.rot, blk.restCenter);
        if (dot(u, wc) < exact::cos(std::min(std::numbers::pi, blk.restBoundRad + 0.05))) continue;
        const Vec3 u0 = mulMatT(blk.rot, u);
        const double sd = evalBlockSignedDist(blk, u0);
        if (sd > bestSd) {
            bestSd = sd;
            bestId = blk.id;
            bestLocal = normalized(u0);
            bestTang = projectTangent(mulMatT(blk.rot, tang), bestLocal);
        }
    }
    return {bestId, bestLocal, bestTang};
}

// Syncs continental crater positions & flight azimuth with rigid SO(3) plate drift, re-binding to daughter blocks after rifts.
void syncCraterDrift(const SpherePlanet& planet, ImpactCrater& c) {
    if (c.blockId < 0 || !planet.tectonics.nucleated) return;
    auto applyBlock = [&](const CrustBlock& blk) {
        c.unitDir = normalized(mulMat(blk.rot, c.blockLocalDir));
        if (length(c.blockLocalImpactDir) > 0.5) {
            c.impactDirTangent = projectTangent(mulMat(blk.rot, c.blockLocalImpactDir), c.unitDir);
        }
    };
    for (const CrustBlock& blk : planet.tectonics.blocks) {
        if (blk.id == c.blockId && evalBlockSignedDist(blk, c.blockLocalDir) > 0.0) {
            applyBlock(blk);
            return;
        }
    }
    // Parent block split along a rift: locate which daughter block now contains c.blockLocalDir.
    int32_t bestId = -1;
    double bestSd = -0.02;
    const CrustBlock* bestBlk = nullptr;
    for (const CrustBlock& blk : planet.tectonics.blocks) {
        const double sd = evalBlockSignedDist(blk, c.blockLocalDir);
        if (sd > bestSd) {
            bestSd = sd;
            bestId = blk.id;
            bestBlk = &blk;
        }
    }
    if (bestBlk) {
        c.blockId = bestId;
        applyBlock(*bestBlk);
    }
}

} // namespace

double planetaryImpactFlux(double planetAgeYears) {
    const double tGyr = std::clamp(planetAgeYears * 1.0e-9, 0.0, 20.0);
    // Neukum & Ivanov (1994) / Hartmann (1970) exponential accretion decay + Late Heavy Bombardment (~0.65 Gyr).
    const double accretionTail = 420.0 * exact::exp(-4.6 * tGyr);
    const double lhbPulse = 110.0 * exact::exp(-exact::pow((tGyr - 0.65) / 0.14, 2.0));
    return 1.0 + accretionTail + lhbPulse;
}

CraterScaling computeImpactScaling(
    double diameterM,
    double velocityKmS,
    double angleDeg,
    ImpactorKind kind,
    double surfaceAirDensityKgM3,
    double targetDensityKgM3,
    double gravityMs2) {
    CraterScaling out{};
    if (!std::isfinite(diameterM) || !std::isfinite(velocityKmS) || diameterM <= 0.05 || velocityKmS <= 0.5) {
        return out;
    }

    const double L = diameterM;
    const double v0 = std::clamp(velocityKmS, 1.0, 75.0) * 1000.0;
    const double clampedAngle = std::clamp(angleDeg, 5.0, 90.0);
    const double thetaRad = clampedAngle * (std::numbers::pi / 180.0);
    const double sinTheta = std::max(0.087, exact::sin(thetaRad));
    const double cosTheta = std::max(0.0, exact::cos(thetaRad));
    const double rhoI = impactorDensity(kind);
    const double rhoT = std::max(500.0, targetDensityKgM3);
    const double g = std::max(0.5, gravityMs2);

    const double mass = (std::numbers::pi / 6.0) * rhoI * L * L * L;
    out.impactorMassKg = mass;
    out.angleDeg = clampedAngle;
    out.energyJoules = 0.5 * mass * v0 * v0;
    out.tntKilotons = out.energyJoules / kTntJPerKt;
    // Collins et al. (2005) eq. 32 thermal fireball radius & luminous efficiency (eta ~ 3e-3).
    out.fireballRadiusM = 0.002 * exact::cbrt(out.energyJoules);
    out.peakThermalJ = 3.0e-3 * out.energyJoules;

    // 1. Atmospheric entry, aerodynamic ram-pressure breakup & pancake airburst (Chyba et al. 1993; Collins et al. 2005).
    double vSurf = v0;
    if (surfaceAirDensityKgM3 > 1e-4) {
        const double rho0 = surfaceAirDensityKgM3;
        const double yi = impactorStrengthPa(kind);
        // Atmospheric deceleration prior to breakup (exponential slab column).
        const double dragParam = (0.75 * kDragCd * rho0 * kAtmoScaleH) / (rhoI * L * sinTheta);
        const double vGroundIntact = v0 * exact::exp(-std::min(12.0, dragParam));

        // Breakup altitude z* where ram pressure rho_air(z*) * v^2 = Y_i (Collins et al. 2005 eq. 10).
        const double pGroundRam = rho0 * v0 * v0;
        if (pGroundRam > yi) {
            const double zStar = kAtmoScaleH * exact::log(pGroundRam / yi);
            const double rhoStar = rho0 * exact::exp(-zStar / kAtmoScaleH);
            // Pancake dispersion scale height l_disp (Chyba et al. 1993; Collins et al. 2005 eq. 12).
            const double dispScale = L * sinTheta * std::sqrt(rhoI / std::max(1e-6, kDragCd * rhoStar));
            const double fpRatio = 7.0; // pancake factor ~7 before catastrophic energy deposition
            const double burstDrop = 2.0 * kAtmoScaleH * exact::log(1.0 + (dispScale / (2.0 * kAtmoScaleH)) * std::sqrt(fpRatio * fpRatio - 1.0));
            const double zBurst = zStar - burstDrop;
            if (zBurst > 0.0) {
                out.airburst = true;
                out.airburstAltM = std::clamp(zBurst, 250.0, 65000.0);
                out.surfaceVelocityMs = 0.0;
                // Vaporized/ablated meteorite smoke cloud enters high atmosphere (Toon et al. 1997).
                out.ejectaDustKg = 0.35 * mass;
                return out;
            }
            // Survived breakup to reach ground with additional pancake drag.
            vSurf = vGroundIntact * std::clamp(1.0 - 0.35 * smooth01(0.0, 2.0 * kAtmoScaleH, zStar), 0.25, 1.0);
        } else {
            vSurf = vGroundIntact;
        }
    }

    out.surfaceVelocityMs = vSurf;
    if (vSurf < 250.0) {
        out.airburst = true;
        out.airburstAltM = 2500.0;
        out.ejectaDustKg = 0.25 * mass;
        return out;
    }

    // 2. Holsapple (1993) / Collins et al. (2005) gravity-regime transient cavity diameter (competent rock).
    const double dtc = 1.161
                     * exact::cbrt(rhoI / rhoT)
                     * exact::pow(L, 0.78)
                     * exact::pow(vSurf, 0.44)
                     * exact::pow(g, -0.22)
                     * exact::cbrt(sinTheta);
    out.transientDiameterM = dtc;

    // 3. Oblique ellipticity (Schultz & Gault 1990; Elbeshausen et al. 2013): circular for theta >= 15 deg,
    //    elongating smoothly downrange up to a/b ~ 2.2 at grazing 5 deg impacts.
    out.ellipticity = 1.0 + 1.2 * smooth01(15.0, 5.0, clampedAngle);

    // 4. Projectile penetration, oblique gouge & surviving arrested mass
    //    (Poncelet 1839; Allen, Mayfield & Morrison 1957; Melosh 1989; Pierazzo & Melosh 2000).
    //    Integrating m v dv/dx = -R_t A - (1/2) C_d rho_t A v^2 yields d = (m / (C_d rho_t A)) * ln(1 + C_d rho_t v^2 / (2 R_t)).
    const double area = 0.25 * std::numbers::pi * L * L;
    constexpr double kRockCd = 1.0;
    const double ponceletPath = (mass / std::max(1.0, kRockCd * rhoT * area))
                              * exact::log(1.0 + (kRockCd * rhoT * vSurf * vSurf) / (2.0 * kTargetStrengthPa));
    const double hydroDepth = L * std::sqrt(rhoI / rhoT);
    const double hyperBlend = smooth01(2500.0, 7500.0, vSurf);
    const double pathM = ponceletPath * (1.0 - hyperBlend) + hydroDepth * hyperBlend;
    out.penetrationDepthM = std::clamp(pathM * sinTheta, 0.2 * L, std::max(2.0 * L, 0.45 * dtc));
    const double gougeAngleW = smooth01(45.0, 25.0, clampedAngle);
    out.gougeLengthM = gougeAngleW > 0.0
        ? std::clamp((pathM * cosTheta + (out.ellipticity - 1.0) * dtc * 0.55) * gougeAngleW, 0.0, 2.5 * dtc)
        : 0.0;

    // Normal shock velocity v_n = v_surf * sin(theta) controls projectile shock vaporization (Pierazzo & Melosh 2000).
    const double vNormal = vSurf * sinTheta;
    const double vMeltLo = (kind == ImpactorKind::Iron) ? 3800.0 : (kind == ImpactorKind::Comet ? 900.0 : 2200.0);
    const double vVapHi  = (kind == ImpactorKind::Iron) ? 13500.0 : (kind == ImpactorKind::Comet ? 4200.0 : 9500.0);
    const double surviveFrac = std::clamp((1.0 - smooth01(vMeltLo, vVapHi, vNormal)) * (0.85 + 0.15 * (1.0 - sinTheta)), 0.0, 0.95);
    out.survivingMassKg = mass * surviveFrac;

    // 5. Simple-to-complex transition on Earth-gravity rock (Melosh 1989; Grieve & Pesonen 1992): D_c ~ 3.2 km.
    const double dc = 3200.0 * (9.81 / g);
    const bool complex = (1.25 * dtc) >= dc;
    if (!complex) {
        out.finalDiameterM = 1.25 * dtc;
        out.depthM = 0.20 * out.finalDiameterM;
        out.rimHeightM = 0.036 * out.finalDiameterM;
        out.centralPeakM = 0.0;
        out.peakRingM = 0.0;
    } else {
        out.finalDiameterM = 1.17 * exact::pow(dtc, 1.13) * exact::pow(dc, -0.13);
        const double dKm = out.finalDiameterM * 0.001;
        // Complex crater depth d_fr (km) = 0.40 * D_km^0.30 (Melosh 1989 / Grieve & Pesonen 1992).
        out.depthM = std::min(out.finalDiameterM * 0.16, 400.0 * exact::pow(std::max(dKm, 0.1), 0.30));
        out.rimHeightM = std::clamp(0.022 * out.finalDiameterM * exact::pow(std::max(1.0, dKm / 3.2), -0.35), 40.0, 2600.0);
        if (out.finalDiameterM < 25000.0) {
            out.centralPeakM = std::clamp(out.depthM * 0.34 * smooth01(dc, dc * 2.5, out.finalDiameterM), 0.0, out.depthM * 0.45);
        } else {
            // Peak-ring & multi-ring impact basins (D >= 25 km, e.g. Chicxulub, Manicouagan, Sudbury).
            out.centralPeakM = out.depthM * 0.14;
            out.peakRingM = std::clamp(out.depthM * 0.32, 80.0, 1400.0);
        }
    }

    const double R = 0.5 * out.finalDiameterM;
    const double aSemi = R * std::sqrt(out.ellipticity);
    out.ejectaRadiusM = std::clamp(aSemi * 3.1, aSemi + 500.0, PlanetRadius * 0.22);
    // Impact melt sheet thickness proxy (Grieve & Cintala 1992): scales super-linearly with diameter above ~5 km.
    out.meltThicknessM = complex ? std::clamp(0.015 * out.finalDiameterM * smooth01(3200.0, 20000.0, out.finalDiameterM), 0.0, 1800.0) : 0.0;

    // Fine wind-transported sub-10 um ejecta dust + vaporized projectile condensate (Toon et al. 1997):
    // transient cavity excavated volume V_tc ~ (pi / 32) * D_tc^3; ~8e-4 fine aerosol mass fraction.
    const double excavatedMassKg = rhoT * (std::numbers::pi / 32.0) * dtc * dtc * dtc;
    const double vaporizedProjKg = std::max(0.0, mass - out.survivingMassKg);
    out.ejectaDustKg = 8.0e-4 * excavatedMassKg + 0.30 * vaporizedProjKg;
    return out;
}

void stepPlanetaryImpacts(SpherePlanet& planet, double fromYears, double toYears) {
    if (!planet.grid || toYears <= fromYears) return;
    const IcoGrid& grid = *planet.grid;
    const double dt = toYears - fromYears;

    // 1. Update continental drift, viscous magma-ocean relaxation, oceanic subduction & fluvial erosion on existing craters.
    for (ImpactCrater& c : planet.craters) {
        syncCraterDrift(planet, c);
        const int32_t cell = locateCell(grid, c.unitDir);
        const size_t idx = size_t(cell);
        const double magma = idx < planet.magmaShare.size() ? double(planet.magmaShare[idx]) : 0.0;
        const double felsicThick = (idx < planet.felsic.size() && grid.area[idx] > 0.0)
            ? (planet.felsic[idx] / grid.area[idx]) : 0.0;
        const double crustAgeYr = idx < planet.crustAge.size() ? double(planet.crustAge[idx]) : 0.0;
        const double rawPrecip = idx < planet.precipitation.size() ? double(planet.precipitation[idx]) : 0.0;
        // During deep-time evolution prior to final climate solve, precipitation is 0; fall back to Earth-mean 0.75 m/yr.
        const double precip = rawPrecip > 0.01 ? rawPrecip : 0.75;
        const double ageYr = std::max(0.0, toYears - c.formedAtYears);

        // Molten magma ocean relaxes impact cavities quickly.
        if (magma > 0.55) {
            c.freshness *= exact::exp(-dt / (8.0 * Myr));
        }

        // Oceanic crust recycles by subduction: once the seafloor at this site is younger than the crater, it is subducted.
        const bool oceanic = felsicThick < 4500.0 && c.blockId < 0;
        if (oceanic && planet.tectonics.nucleated && ageYr > crustAgeYr + 35.0 * Myr) {
            c.freshness = 0.0;
            continue;
        }

        // Subaerial fluvial & glacial weathering timescale scales strongly with crater diameter and aridity.
        if (planet.surfaceWater > 0.0) {
            const double dKm = std::max(1.0, (2.0 * c.radiusM) * 0.001);
            const double tauErodeYr = 55.0 * Myr * exact::pow(dKm / 10.0, 1.35) / (0.28 + 1.15 * std::clamp(precip, 0.05, 2.5));
            c.freshness *= exact::exp(-dt / std::max(8.0 * Myr, tauErodeYr));
        } else {
            // Airless/dry early crust erodes very slowly (impact gardening only).
            c.freshness *= exact::exp(-dt / (1800.0 * Myr));
        }
    }
    std::erase_if(planet.craters, [](const ImpactCrater& c) { return c.freshness < 0.06; });

    // 2. Generate deterministic deep-time impacts across fixed 10 Myr windows in (fromYears, toYears].
    const int64_t wStart = int64_t(std::floor(fromYears / kGeoWindowYr));
    const int64_t wEnd = int64_t(std::floor(toYears / kGeoWindowYr));
    for (int64_t w = wStart; w <= wEnd; ++w) {
        const double winBegin = double(w) * kGeoWindowYr;
        const double winMid = winBegin + 0.5 * kGeoWindowYr;
        const double flux = planetaryImpactFlux(winMid);
        // Expected major cratering events per 10 Myr window (~0.35 at 4.6 Gyr -> ~6..12 during Hadean/LHB, capped per window).
        const int slots = std::clamp(int(std::ceil(0.45 * std::sqrt(flux))), 1, 8);
        const double probPerSlot = std::clamp(0.32 * std::sqrt(flux) / double(slots), 0.05, 0.85);

        for (int s = 0; s < slots; ++s) {
            const uint64_t key = planet.seed
                               ^ (uint64_t(w) * 0x9e3779b97f4a7c15ULL)
                               ^ (uint64_t(s) * 0xbf58476d1ce4e5b9ULL)
                               ^ 0x494d5041435453ULL;
            if (unitHash(key ^ 0x01ULL) >= probPerSlot) continue;

            const double tImpact = winBegin + unitHash(key ^ 0x02ULL) * kGeoWindowYr;
            if (tImpact <= fromYears || tImpact > toYears) continue;

            // Steep power-law size distribution (L in [140 m .. 24 km], heavier tail in Hadean/LHB!).
            const double uSize = std::max(1e-4, unitHash(key ^ 0x03ULL));
            const double earlyScale = 1.0 + 1.8 * smooth01(1.8e9, 0.3e9, tImpact);
            const double diamM = std::clamp(180.0 * earlyScale * exact::pow(uSize, -0.44), 140.0, 26000.0);
            const double velKmS = 14.0 + 16.0 * unitHash(key ^ 0x04ULL);
            // Shoemaker (1962): sin^2(theta) uniform in [sin^2(6 deg), 1] -> median 45 deg, ~7% oblique (< 15 deg).
            const double sinSq = std::clamp(unitHash(key ^ 0x05ULL), 0.011, 1.0);
            const double angleDeg = exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double uKind = unitHash(key ^ 0x06ULL);
            const ImpactorKind kind = uKind < 0.80 ? ImpactorKind::Stony : (uKind < 0.92 ? ImpactorKind::Iron : ImpactorKind::Comet);

            const CraterScaling sc = computeImpactScaling(diamM, velKmS, angleDeg, kind);
            if (sc.airburst || sc.finalDiameterM < 2000.0) continue;

            const Vec3 dir = randomSphereDir(key ^ 0x07ULL);
            const Vec3 flightTang = randomTangentDir(dir, key ^ 0x08ULL);
            const int32_t cell = locateCell(grid, dir);
            const double magma = size_t(cell) < planet.magmaShare.size() ? double(planet.magmaShare[size_t(cell)]) : 0.0;
            // Pure liquid magma ocean swallows small craters instantly; only giant basins survive Hadean cooling.
            if (magma > 0.78 && sc.finalDiameterM < 60000.0) continue;

            const BlockAttach att = attachToBlock(planet, dir, flightTang);
            const double R = 0.5 * sc.finalDiameterM;
            ImpactCrater crater{};
            crater.id = scramble(key);
            crater.unitDir = dir;
            crater.blockLocalDir = att.localDir;
            crater.impactDirTangent = flightTang;
            crater.blockLocalImpactDir = att.localTangent;
            crater.blockId = att.blockId;
            crater.kind = kind;
            crater.formedAtYears = tImpact;
            crater.impactAngleDeg = angleDeg;
            crater.ellipticity = sc.ellipticity;
            crater.radiusM = R;
            crater.depthM = sc.depthM;
            crater.rimHeightM = sc.rimHeightM;
            crater.centralPeakM = sc.centralPeakM;
            crater.peakRingM = sc.peakRingM;
            crater.ejectaRadiusM = sc.ejectaRadiusM;
            crater.meltThicknessM = sc.meltThicknessM;
            crater.survivingMassKg = sc.survivingMassKg;
            crater.cosReach = exact::cos(std::min(std::numbers::pi, sc.ejectaRadiusM / PlanetRadius));
            crater.energyJoules = sc.energyJoules;
            crater.freshness = (magma > 0.55) ? 0.55 : 1.0;
            // Apply partial erosion over the remainder of the birth step [tImpact, toYears] for step-size invariance.
            const double birthRem = std::max(0.0, toYears - tImpact);
            if (birthRem > 0.0) {
                const double rawP = size_t(cell) < planet.precipitation.size() ? double(planet.precipitation[size_t(cell)]) : 0.0;
                const double p = rawP > 0.01 ? rawP : 0.75;
                if (magma > 0.55) crater.freshness *= exact::exp(-birthRem / (8.0 * Myr));
                if (planet.surfaceWater > 0.0) {
                    const double dKm = std::max(1.0, (2.0 * crater.radiusM) * 0.001);
                    const double tauErodeYr = 55.0 * Myr * exact::pow(dKm / 10.0, 1.35) / (0.28 + 1.15 * std::clamp(p, 0.05, 2.5));
                    crater.freshness *= exact::exp(-birthRem / std::max(8.0 * Myr, tauErodeYr));
                } else {
                    crater.freshness *= exact::exp(-birthRem / (1800.0 * Myr));
                }
            }
            crater.excavatedOnGrid = false;
            if (crater.freshness >= 0.06) {
                planet.craters.push_back(crater);
            }
        }
    }

    // Keep the strongest / largest preserved geological craters capped for fast O(N) queries.
    if (planet.craters.size() > kMaxPreservedCraters) {
        std::sort(planet.craters.begin(), planet.craters.end(), [](const ImpactCrater& a, const ImpactCrater& b) {
            const double sa = a.radiusM * a.freshness;
            const double sb = b.radiusM * b.freshness;
            return sa != sb ? (sa > sb) : (a.id < b.id);
        });
        planet.craters.resize(kMaxPreservedCraters);
    }
}

bool applyCratersToPlanet(SpherePlanet& planet) {
    if (!planet.grid || planet.craters.empty()) return false;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.felsic.size() != n || planet.basalt.size() != n || planet.sediment.size() != n) return false;
    if (planet.basaltSediment.size() != n) planet.basaltSediment.assign(n, 0.0);
    bool excavatedAny = false;

    for (ImpactCrater& c : planet.craters) {
        syncCraterDrift(planet, c);
        if (c.excavatedOnGrid || c.radiusM < 25000.0 || c.freshness < 0.12) continue;

        const double R = c.radiusM;
        const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell);
        const double bSemi = R / std::sqrt(ell);
        const double outerR = std::min(c.ejectaRadiusM, 2.6 * aSemi);
        const double cosOuter = exact::cos(std::min(std::numbers::pi, outerR / PlanetRadius));
        const double maxExcDepth = std::min(c.depthM * 0.85 * c.freshness, 3200.0);
        const Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : Vec3{};
        const Vec3 side = length(fwd) > 0.5 ? cross(c.unitDir, fwd) : Vec3{};
        const double obliq = smooth01(35.0, 10.0, c.impactAngleDeg);

        // Pass 1: conservatively excavate cavity interior (rhoEll < 0.88) and gather asymmetric ejecta-collar weights.
        double totalFelsicExc = 0.0;
        double totalBasaltExc = 0.0;
        std::vector<std::pair<size_t, double>> collar;
        double collarWeightSum = 0.0;

        for (size_t i = 0; i < n; ++i) {
            const double cd = dot(grid.centre[i], c.unitDir);
            if (cd < cosOuter) continue;
            const double r = exact::acos(std::clamp(cd, -1.0, 1.0)) * PlanetRadius;
            double rho = r / R;
            double azimuthW = 1.0;
            if (length(fwd) > 0.5 && r > 1.0) {
                const Vec3 radDir = projectTangent(grid.centre[i] - c.unitDir * cd, c.unitDir);
                const double cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
                const double sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
                const double xPar = r * cosPhi;
                const double xPerp = r * sinPhi;
                rho = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
                // Oblique butterfly ejecta redistribution on macro IcoGrid (Schultz & Gault 1990).
                azimuthW = std::max(0.15, 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5) + 0.35 * cosPhi
                                                         - 0.55 * smooth01(-0.35, -0.95, cosPhi)));
            }

            if (rho < 0.88) {
                const double bowlFrac = std::max(0.0, 1.0 - (rho / 0.88) * (rho / 0.88));
                const double wantVol = maxExcDepth * bowlFrac * grid.area[i];
                const double availF = planet.felsic[i] + planet.sediment[i];
                const double availB = planet.basalt[i] + planet.basaltSediment[i];
                const double availTot = availF + availB;
                if (availTot <= 1.0) continue;

                // Never excavate more than 45% of a cell's crustal column so basement remains intact.
                const double takeTot = std::min(wantVol, 0.45 * availTot);
                const double fShare = availF / availTot;
                double takeF = takeTot * fShare;
                double takeB = takeTot - takeF;

                // Remove loose cover first, then intact bedrock (exact finite-volume conservation).
                const double fromSed = std::min(planet.sediment[i], takeF);
                planet.sediment[i] -= fromSed;
                const double fromFel = std::min(planet.felsic[i], takeF - fromSed);
                planet.felsic[i] -= fromFel;
                totalFelsicExc += fromSed + fromFel;

                const double fromBSed = std::min(planet.basaltSediment[i], takeB);
                planet.basaltSediment[i] -= fromBSed;
                const double fromBas = std::min(planet.basalt[i], takeB - fromBSed);
                planet.basalt[i] -= fromBas;
                totalBasaltExc += fromBSed + fromBas;

                // Shock-heating & decompression melt sheet in basin floor.
                if (i < planet.mantleTemp.size()) {
                    planet.mantleTemp[i] = float(std::min(450.0, double(planet.mantleTemp[i]) + 180.0 * bowlFrac * c.freshness));
                }
                if (i < planet.crustAge.size()) {
                    const double craterAge = std::max(0.0, planet.time - c.formedAtYears);
                    planet.crustAge[i] = float(std::min(double(planet.crustAge[i]), craterAge));
                }
            } else if (r <= outerR) {
                // Housen et al. (1983) / Schultz & Gault (1990) asymmetric ejecta blanket weight ~ azimuthW * rho^-3 * area.
                const double w = grid.area[i] * azimuthW / exact::pow(std::max(0.90, rho), 3.0);
                collar.emplace_back(i, w);
                collarWeightSum += w;
            }
        }

        // Pass 2: conservatively deposit 100% of excavated volume onto the ejecta collar (exact zero net mass change!).
        if (collarWeightSum > 0.0 && (totalFelsicExc > 0.0 || totalBasaltExc > 0.0)) {
            const double invW = 1.0 / collarWeightSum;
            for (const auto& [idx, w] : collar) {
                const double share = w * invW;
                planet.sediment[idx] += totalFelsicExc * share;
                planet.basaltSediment[idx] += totalBasaltExc * share;
            }
            c.excavatedOnGrid = true;
            excavatedAny = true;
        } else if (totalFelsicExc > 0.0 || totalBasaltExc > 0.0) {
            // Sub-grid basin without collar cells: return volume to center cell and leave excavatedOnGrid=false
            // so analytic relief keeps 100% of its un-excavated bowl depth.
            const size_t center = size_t(locateCell(grid, c.unitDir));
            planet.sediment[center] += totalFelsicExc;
            planet.basaltSediment[center] += totalBasaltExc;
        }
    }
    return excavatedAny;
}

ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, Vec3 unitDir,
                                  double filterMeters, uint64_t seed, double planetAgeYears) {
    ImpactRelief out{};
    if (craters.empty()) return out;
    const Vec3 u = normalized(unitDir);
    double bestScore = 0.0;

    for (const ImpactCrater& c : craters) {
        if (c.freshness <= 0.04 || c.radiusM <= 10.0 || c.ejectaRadiusM <= 10.0) continue;
        const double cd = dot(u, c.unitDir);
        if (cd < c.cosReach) continue;

        // Nyquist anti-aliasing so sub-pixel craters fade out smoothly on coarse far-LOD cubes.
        const double mip = filterMeters > 0.0 ? smooth01(0.45 * filterMeters, 1.80 * filterMeters, c.radiusM) : 1.0;
        if (mip <= 0.002) continue;

        const double ang = exact::acos(std::clamp(cd, -1.0, 1.0));
        const double r = ang * PlanetRadius;
        const double R = c.radiusM;
        const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
        const double aSemi = R * std::sqrt(ell);
        const double bSemi = R / std::sqrt(ell);

        // Smooth radial outer envelope strictly vanishes before r == c.ejectaRadiusM (cd == c.cosReach),
        // preventing any C^0 cliff at the culling boundary even for elliptical oblique basins.
        const double reachStart = 0.82 * c.ejectaRadiusM;
        const double reachEnd = 0.99 * c.ejectaRadiusM;
        const double reachEnv = 1.0 - smooth01(reachStart, reachEnd, r);
        if (reachEnv <= 1e-6) continue;
        const double dReachDr = -dSmooth01(reachStart, reachEnd, r);

        // Tangent unit radial vector pointing away from crater center along S^2.
        const Vec3 rawTang = u - c.unitDir * cd;
        const double tangLen = length(rawTang);
        const Vec3 radDir = tangLen > 1e-12 ? (rawTang * (1.0 / tangLen)) : Vec3{};

        // Oblique impact tangent frame: fwd points downrange along projectile flight, side is crossrange.
        const Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : Vec3{};
        const bool hasFlightAxis = length(fwd) > 0.5;
        const Vec3 side = hasFlightAxis ? cross(c.unitDir, fwd) : Vec3{};

        double rho = r / R;
        Vec3 gradRho = radDir * (1.0 / R);
        double cosPhi = 0.0;
        double sinPhi = 0.0;
        double xPar = 0.0;
        double xPerp = 0.0;
        if (hasFlightAxis && tangLen > 1e-12) {
            cosPhi = std::clamp(dot(radDir, fwd), -1.0, 1.0);
            sinPhi = std::clamp(dot(radDir, side), -1.0, 1.0);
            xPar = r * cosPhi;
            xPerp = r * sinPhi;
            const double ux = xPar / aSemi;
            const double uy = xPerp / bSemi;
            rho = std::sqrt(ux * ux + uy * uy);
            if (rho > 1e-9) {
                gradRho = (fwd * (xPar / (aSemi * aSemi)) + side * (xPerp / (bSemi * bSemi))) * (1.0 / rho);
            }
        }
        // Safe early cull before rimJitter (max rimJitter 1.14 * 3.1 = 3.534 < 3.6).
        if (rho >= 3.6) continue;

        // Gentle organic rim & ejecta azimuthal irregularity so craters look eroded, never synthetic circles.
        const double rimJitter = 1.0 + 0.08 * gradientNoise3(seed ^ c.id, u.x * (PlanetRadius / (R * 0.45)),
                                                             u.y * (PlanetRadius / (R * 0.45)),
                                                             u.z * (PlanetRadius / (R * 0.45)));
        const double invJitter = 1.0 / std::clamp(rimJitter, 0.86, 1.14);
        const double rhoEff = rho * invJitter;
        if (rhoEff >= 3.1) continue;

        // Oblique butterfly ejecta & asymmetric rim modulation (Schultz & Gault 1990):
        // uprange forbidden zone (cosPhi < -0.35), crossrange butterfly wings (sin^2 phi), higher downrange rim.
        const double obliq = hasFlightAxis ? smooth01(35.0, 10.0, c.impactAngleDeg) : 0.0;
        double butterfly = 1.0;
        double dButterflyDphi = 0.0;
        if (obliq > 1e-4 && tangLen > 1e-12) {
            const double rawB = 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5)
                                               + 0.35 * cosPhi
                                               - 0.55 * smooth01(-0.35, -0.95, cosPhi));
            butterfly = std::max(0.12, rawB);
            if (rawB > 0.12) {
                const double dForbDCos = dSmooth01(-0.35, -0.95, cosPhi);
                dButterflyDphi = obliq * (0.90 * sinPhi * cosPhi - 0.35 * sinPhi + 0.55 * dForbDCos * sinPhi);
            }
        }
        const Vec3 azimDir = (hasFlightAxis && tangLen > 1e-12) ? (side * cosPhi - fwd * sinPhi) : Vec3{};

        // For giant craters already excavated onto IcoGrid, scale down macro bowl depth to avoid double-excavating
        // while keeping crisp sub-111 km terraced rims, central peaks, and peak rings!
        const double bowlScale = c.excavatedOnGrid ? 0.35 : 1.0;
        const double f = c.freshness * mip;
        const double depth = c.depthM * f * bowlScale;
        const double rimH = c.rimHeightM * f * (0.75 + 0.25 * butterfly);
        const double dRimDphi = c.rimHeightM * f * 0.25 * dButterflyDphi;
        const double peakH = c.centralPeakM * f;
        const double ringH = c.peakRingM * f;

        double h = 0.0;
        double dhdrho = 0.0;
        double dhdphi = 0.0;

        if (rhoEff < 1.0) {
            const bool complex = (2.0 * R) >= 3200.0;
            if (!complex) {
                // Simple bowl crater: smooth parabolic cavity rising to asymmetric rimH at rho = 1.
                const double t = rhoEff * rhoEff;
                h = -depth * (1.0 - t) + rimH * t * t;
                dhdrho = 2.0 * depth * rhoEff + 4.0 * rimH * t * rhoEff;
                dhdphi = dRimDphi * t * t;
            } else {
                // Complex terraced crater: flat melt-sheet floor, steep slumped inner wall, raised rim.
                const double wallT = smooth01(0.62, 1.0, rhoEff);
                const double dWall = dSmooth01(0.62, 1.0, rhoEff);
                const double terrArg = std::clamp((rhoEff - 0.65) / 0.35, 0.0, 1.0) * 2.0 * std::numbers::pi;
                const double terrEnv = smooth01(0.65, 0.78, rhoEff) * (1.0 - smooth01(0.92, 1.0, rhoEff));
                const double terrace = 0.06 * depth * exact::sin(terrArg);
                h = -depth * (1.0 - wallT) + rimH * wallT + terrace * terrEnv;
                dhdrho = (depth + rimH) * dWall + 0.06 * depth * exact::cos(terrArg) * (2.0 * std::numbers::pi / 0.35) * terrEnv;
                dhdphi = dRimDphi * wallT;

                // Central rebound peak inside rho < 0.50 (Gaussian decays below 1e-5 at cutoff).
                if (peakH > 1.0 && rhoEff < 0.50) {
                    const double s = rhoEff / 0.14;
                    const double e = exact::exp(-s * s);
                    h += peakH * e;
                    dhdrho += peakH * e * (-2.0 * s / 0.14);
                }
                // Inner peak-ring ridge at rho ~ 0.48 for multi-ring basins (D >= 25 km).
                if (ringH > 1.0 && rhoEff > 0.18 && rhoEff < 0.78) {
                    const double s = (rhoEff - 0.48) / 0.085;
                    const double e = exact::exp(-s * s);
                    h += ringH * e;
                    dhdrho += ringH * e * (-2.0 * s / 0.085);
                }
            }
            const double floorMelt = (1.0 - smooth01(0.55, 0.88, rhoEff)) * c.freshness * reachEnv;
            out.meltSheet = std::max(out.meltSheet, floorMelt);
            out.ejecta = std::max(out.ejecta, smooth01(0.82, 1.0, rhoEff) * butterfly * c.freshness * reachEnv);

            // Carslaw & Jaeger (1959) 1D conductive cooling of a finite-thickness floor melt sheet (surface flux decay).
            if (planetAgeYears >= c.formedAtYears && c.meltThicknessM > 1.0 && floorMelt > 0.02) {
                const double ageSec = std::max(60.0, (planetAgeYears - c.formedAtYears) * kSecondsPerYear);
                const double uDiff = c.meltThicknessM / (2.0 * std::sqrt(kRockThermalDiff * ageSec));
                const double coolFrac = exact::erf(uDiff) * (1.0 - exact::exp(-std::min(40.0, uDiff * uDiff)));
                out.residualHeatK = std::max(out.residualHeatK, 350.0 * coolFrac * floorMelt);
            }

            // Arrested unvaporized meteorite/core exposure near the downrange floor end (Pierazzo & Melosh 2000).
            if (c.survivingMassKg > 1.0e4 && rhoEff < 0.55) {
                const double downBias = hasFlightAxis ? smooth01(-0.1, 0.75, cosPhi) : 1.0;
                const double coreSpot = (1.0 - smooth01(0.08, 0.36, std::abs(rhoEff - 0.25))) * downBias * c.freshness * reachEnv;
                if (coreSpot > out.meteoriteCore) {
                    out.meteoriteCore = coreSpot;
                    out.meteoriteCoreKind = c.kind;
                }
            }
        } else {
            // Raised structural rim decaying smoothly into Housen et al. (1983) / Schultz & Gault (1990) butterfly ejecta.
            // Smoothly blend inner rim factor (0.75 + 0.25 * butterfly) -> full butterfly over rhoEff in [1.0, 1.45]
            // so height and azimuthal gradient are strictly C^0-continuous across the crater rim (rhoEff == 1.0).
            const double taper = 1.0 - smooth01(2.2, 3.1, rhoEff);
            const double dTaper = -dSmooth01(2.2, 3.1, rhoEff);
            const double invRho3 = 1.0 / (rhoEff * rhoEff * rhoEff);
            const double outBlend = smooth01(1.0, 1.45, rhoEff);
            const double dOutBlend = dSmooth01(1.0, 1.45, rhoEff);
            const double rimFactor = 0.75 + 0.25 * butterfly;
            const double outFactor = rimFactor + outBlend * 0.75 * (butterfly - 1.0);
            const double dOutFactorDrho = dOutBlend * 0.75 * (butterfly - 1.0);
            const double dOutFactorDphi = (0.25 + 0.75 * outBlend) * dButterflyDphi;
            const double rimScale = c.rimHeightM * f;
            h = rimScale * outFactor * invRho3 * taper;
            dhdrho = rimScale * (dOutFactorDrho * invRho3 * taper
                                 + outFactor * ((-3.0 * invRho3 / rhoEff) * taper + invRho3 * dTaper));
            dhdphi = rimScale * dOutFactorDphi * invRho3 * taper;
            out.ejecta = std::max(out.ejecta, std::min(1.0, invRho3 * taper * butterfly * c.freshness * reachEnv));
        }

        // Oblique uprange entry gouge / trench for shallow impacts (theta < 25 deg, xPar < 0), C^1-ramped at xPar == 0.
        Vec3 gougeGrad{};
        if (hasFlightAxis && c.impactAngleDeg < 25.0 && xPar < 0.0 && rhoEff > 0.70 && rhoEff < 1.85) {
            const double gougeW = smooth01(25.0, 8.0, c.impactAngleDeg);
            const double upRamp = smooth01(0.0, -0.25 * aSemi, xPar);
            const double dUpRampDx = dSmooth01(0.0, -0.25 * aSemi, xPar);
            const double alongEnv = smooth01(0.70, 0.95, rhoEff) * (1.0 - smooth01(1.30, 1.85, rhoEff));
            const double crossScale = std::max(1.0, 0.34 * bSemi);
            const double crossS = xPerp / crossScale;
            const double crossEnv = exact::exp(-crossS * crossS);
            const double gougeDepth = 0.22 * depth * gougeW;
            const double gVal = -gougeDepth * alongEnv * crossEnv * upRamp;
            h += gVal;
            const double dAlong = dSmooth01(0.70, 0.95, rhoEff) * (1.0 - smooth01(1.30, 1.85, rhoEff))
                                - smooth01(0.70, 0.95, rhoEff) * dSmooth01(1.30, 1.85, rhoEff);
            gougeGrad = gradRho * (-gougeDepth * dAlong * crossEnv * upRamp * invJitter)
                      + side * (-gougeDepth * alongEnv * crossEnv * upRamp * (-2.0 * crossS / crossScale))
                      + fwd * (-gougeDepth * alongEnv * crossEnv * dUpRampDx);
        }

        const double hEnv = h * reachEnv;
        Vec3 totalGrad = (gradRho * (dhdrho * invJitter) + gougeGrad) * reachEnv;
        if (r > 1e-6 && std::abs(dhdphi) > 1e-12) {
            totalGrad = totalGrad + azimDir * ((dhdphi / r) * reachEnv);
        }
        if (tangLen > 1e-12 && std::abs(dReachDr) > 1e-12) {
            totalGrad = totalGrad + radDir * (h * dReachDr);
        }

        out.offset += hEnv;
        out.grad = out.grad + totalGrad;

        const double score = (rho < 1.0 ? 2.0 : 1.0) * (1.0 - std::min(1.0, rho / 3.1)) * c.freshness;
        if (score > bestScore) {
            bestScore = score;
            out.dominant = &c;
        }
    }
    return out;
}

ImpactSummary summarizeImpacts(const SpherePlanet& planet, const std::vector<ImpactEvent>& events, Vec3 unitDir) {
    ImpactSummary sum{};
    sum.preservedCraters = int(planet.craters.size());
    sum.activeBolides = int(events.size());
    const Vec3 u = normalized(unitDir);
    for (const ImpactCrater& c : planet.craters) {
        const double cd = std::clamp(dot(u, c.unitDir), -1.0, 1.0);
        const double r = exact::acos(cd) * PlanetRadius;
        const double distKm = r * 0.001;
        if (distKm < sum.nearestCraterKm) {
            sum.nearestCraterKm = distKm;
            sum.nearestCraterDiamKm = (2.0 * c.radiusM) * 0.001;
            sum.nearestCraterAgeMyr = std::max(0.0, planet.time - c.formedAtYears) * 1.0e-6;
            sum.nearestCraterFreshness = c.freshness;
            sum.nearestCraterAngleDeg = c.impactAngleDeg;
            sum.nearestCraterEllipticity = c.ellipticity;
            double rhoEll = c.radiusM > 1.0 ? (r / c.radiusM) : 1e9;
            const Vec3 fwd = length(c.impactDirTangent) > 0.5 ? projectTangent(c.impactDirTangent, c.unitDir) : Vec3{};
            if (c.radiusM > 1.0 && length(fwd) > 0.5 && r > 1.0) {
                const Vec3 side = cross(c.unitDir, fwd);
                const Vec3 radDir = projectTangent(u - c.unitDir * cd, c.unitDir);
                const double ell = std::clamp(c.ellipticity, 1.0, 2.4);
                const double aSemi = c.radiusM * std::sqrt(ell);
                const double bSemi = c.radiusM / std::sqrt(ell);
                const double xPar = r * dot(radDir, fwd);
                const double xPerp = r * dot(radDir, side);
                rhoEll = std::sqrt((xPar / aSemi) * (xPar / aSemi) + (xPerp / bSemi) * (xPerp / bSemi));
            }
            sum.insideCrater = rhoEll <= 1.15;
        }
    }
    return sum;
}

} // namespace derivean::sim
