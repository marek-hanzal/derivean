// Cohesive deep-time planetary impact cratering & live bolide/airburst physics (~717 lines):
// Neukum & Ivanov (1994) bombardment chronology, Chyba et al. (1993) atmospheric airburst breakup,
// Holsapple (1993) / Melosh (1989) / Grieve & Cintala (1992) / Collins et al. (2005) crater scaling & blast overpressure,
// conservative finite-volume crustal excavation on IcoGrid, continental-drift tracking, and Brown et al. (2002) live bolides.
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

constexpr double kTntJPerKt = 4.184e12;      // J per kiloton TNT
constexpr double kAtmoScaleH = 8000.0;       // m exponential atmospheric scale height
constexpr double kDragCd = 2.0;              // hypersonic blunt-body drag coefficient
constexpr double kGeoWindowYr = 10.0 * Myr;  // fixed 10 Myr deep-time bombardment cadence window
constexpr double kLiveWindowSec = 4.0 * 3600.0; // 4-hour deterministic live bolide window
constexpr size_t kMaxPreservedCraters = 96;

double unitHash(uint64_t h) {
    const uint64_t m = scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

double smooth01(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

Vec3 randomSphereDir(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * exact::cos(phi), r * exact::sin(phi), z};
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

// Finds the continental CrustBlock containing `u` (if any) and returns (blockId, rest-frame localDir).
std::pair<int32_t, Vec3> attachToBlock(const SpherePlanet& planet, Vec3 u) {
    if (!planet.tectonics.nucleated) return {-1, u};
    int32_t bestId = -1;
    double bestSd = 0.0;
    Vec3 bestLocal = u;
    for (const CrustBlock& blk : planet.tectonics.blocks) {
        const Vec3 wc = mulMat(blk.rot, blk.restCenter);
        if (dot(u, wc) < exact::cos(std::min(std::numbers::pi, blk.restBoundRad + 0.05))) continue;
        const Vec3 u0 = mulMatT(blk.rot, u);
        const double sd = evalBlockSignedDist(blk, u0);
        if (sd > bestSd) {
            bestSd = sd;
            bestId = blk.id;
            bestLocal = normalized(u0);
        }
    }
    return {bestId, bestLocal};
}

// Syncs continental crater positions with rigid SO(3) plate drift, re-binding to daughter blocks after rifts.
void syncCraterDrift(const SpherePlanet& planet, ImpactCrater& c) {
    if (c.blockId < 0 || !planet.tectonics.nucleated) return;
    for (const CrustBlock& blk : planet.tectonics.blocks) {
        if (blk.id == c.blockId && evalBlockSignedDist(blk, c.blockLocalDir) > 0.0) {
            c.unitDir = normalized(mulMat(blk.rot, c.blockLocalDir));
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
        c.unitDir = normalized(mulMat(bestBlk->rot, c.blockLocalDir));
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
    const double thetaRad = std::clamp(angleDeg, 5.0, 90.0) * (std::numbers::pi / 180.0);
    const double sinTheta = std::max(0.087, exact::sin(thetaRad));
    const double rhoI = impactorDensity(kind);
    const double rhoT = std::max(500.0, targetDensityKgM3);
    const double g = std::max(0.5, gravityMs2);

    const double mass = (std::numbers::pi / 6.0) * rhoI * L * L * L;
    out.energyJoules = 0.5 * mass * v0 * v0;
    out.tntKilotons = out.energyJoules / kTntJPerKt;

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

    // 3. Simple-to-complex transition on Earth-gravity rock (Melosh 1989; Grieve & Pesonen 1992): D_c ~ 3.2 km.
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
    out.ejectaRadiusM = std::clamp(R * 3.1, R + 500.0, PlanetRadius * 0.22);
    // Impact melt sheet thickness proxy (Grieve & Cintala 1992): scales super-linearly with diameter above ~5 km.
    out.meltThicknessM = complex ? std::clamp(0.015 * out.finalDiameterM * smooth01(3200.0, 20000.0, out.finalDiameterM), 0.0, 1800.0) : 0.0;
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
            // Shoemaker (1962): sin^2(theta) uniform -> most probable angle 45 deg.
            const double sinSq = std::clamp(unitHash(key ^ 0x05ULL), 0.08, 1.0);
            const double angleDeg = exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double uKind = unitHash(key ^ 0x06ULL);
            const ImpactorKind kind = uKind < 0.80 ? ImpactorKind::Stony : (uKind < 0.92 ? ImpactorKind::Iron : ImpactorKind::Comet);

            const CraterScaling sc = computeImpactScaling(diamM, velKmS, angleDeg, kind);
            if (sc.airburst || sc.finalDiameterM < 2000.0) continue;

            const Vec3 dir = randomSphereDir(key ^ 0x07ULL);
            const int32_t cell = locateCell(grid, dir);
            const double magma = size_t(cell) < planet.magmaShare.size() ? double(planet.magmaShare[size_t(cell)]) : 0.0;
            // Pure liquid magma ocean swallows small craters instantly; only giant basins survive Hadean cooling.
            if (magma > 0.78 && sc.finalDiameterM < 60000.0) continue;

            const auto [blkId, blkLocal] = attachToBlock(planet, dir);
            const double R = 0.5 * sc.finalDiameterM;
            ImpactCrater crater{};
            crater.id = scramble(key);
            crater.unitDir = dir;
            crater.blockLocalDir = blkLocal;
            crater.blockId = blkId;
            crater.formedAtYears = tImpact;
            crater.radiusM = R;
            crater.depthM = sc.depthM;
            crater.rimHeightM = sc.rimHeightM;
            crater.centralPeakM = sc.centralPeakM;
            crater.peakRingM = sc.peakRingM;
            crater.ejectaRadiusM = sc.ejectaRadiusM;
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
        const double outerR = std::min(c.ejectaRadiusM, 2.6 * R);
        const double cosOuter = exact::cos(std::min(std::numbers::pi, outerR / PlanetRadius));
        const double maxExcDepth = std::min(c.depthM * 0.85 * c.freshness, 3200.0);

        // Pass 1: conservatively excavate cavity interior (r < 0.88 R) and gather ejecta-collar weights (0.88 R <= r <= outerR).
        double totalFelsicExc = 0.0;
        double totalBasaltExc = 0.0;
        std::vector<std::pair<size_t, double>> collar;
        double collarWeightSum = 0.0;

        for (size_t i = 0; i < n; ++i) {
            const double cd = dot(grid.centre[i], c.unitDir);
            if (cd < cosOuter) continue;
            const double r = exact::acos(std::clamp(cd, -1.0, 1.0)) * PlanetRadius;
            const double rho = r / R;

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
                // Housen et al. (1983) / Melosh (1989) ejecta blanket weight ~ rho^-3 * area.
                const double w = grid.area[i] / exact::pow(std::max(0.90, rho), 3.0);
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

ImpactRelief evaluateImpactRelief(const std::vector<ImpactCrater>& craters, Vec3 unitDir, double filterMeters, uint64_t seed) {
    ImpactRelief out{};
    if (craters.empty()) return out;
    const Vec3 u = normalized(unitDir);
    double bestScore = 0.0;

    for (const ImpactCrater& c : craters) {
        if (c.freshness <= 0.04 || c.radiusM <= 10.0) continue;
        const double cd = dot(u, c.unitDir);
        if (cd < c.cosReach) continue;

        // Nyquist anti-aliasing so sub-pixel craters fade out smoothly on coarse far-LOD cubes.
        const double mip = filterMeters > 0.0 ? smooth01(0.45 * filterMeters, 1.80 * filterMeters, c.radiusM) : 1.0;
        if (mip <= 0.002) continue;

        const double ang = exact::acos(std::clamp(cd, -1.0, 1.0));
        const double r = ang * PlanetRadius;
        const double R = c.radiusM;
        const double rho = r / R;
        if (rho >= 3.2) continue;

        // Tangent unit radial vector pointing away from crater center along S^2.
        const Vec3 rawTang = u - c.unitDir * cd;
        const double tangLen = length(rawTang);
        const Vec3 radDir = tangLen > 1e-12 ? (rawTang * (1.0 / tangLen)) : Vec3{};

        // Gentle organic rim & ejecta azimuthal irregularity so craters look eroded, never synthetic circles.
        const double rimJitter = 1.0 + 0.08 * gradientNoise3(seed ^ c.id, u.x * (PlanetRadius / (R * 0.45)),
                                                             u.y * (PlanetRadius / (R * 0.45)),
                                                             u.z * (PlanetRadius / (R * 0.45)));
        const double invJitter = 1.0 / std::clamp(rimJitter, 0.86, 1.14);
        const double rhoEff = rho * invJitter;

        // Smooth radial outer envelope strictly vanishes before r == c.ejectaRadiusM (cd == c.cosReach),
        // preventing any C^0 cliff at the culling boundary even when rimJitter > 1 or ejectaRadiusM is capped.
        const double reachStart = 0.82 * c.ejectaRadiusM;
        const double reachEnd = 0.99 * c.ejectaRadiusM;
        const double reachEnv = 1.0 - smooth01(reachStart, reachEnd, r);
        if (reachEnv <= 1e-6) continue;
        const double dReachDr = (r > reachStart && r < reachEnd)
            ? (-6.0 * ((r - reachStart) / (reachEnd - reachStart))
               * (1.0 - (r - reachStart) / (reachEnd - reachStart)) / (reachEnd - reachStart))
            : 0.0;

        // For giant craters already excavated onto IcoGrid, scale down macro bowl depth to avoid double-excavating
        // while keeping crisp sub-111 km terraced rims, central peaks, and peak rings!
        const double bowlScale = c.excavatedOnGrid ? 0.35 : 1.0;
        const double f = c.freshness * mip;
        const double depth = c.depthM * f * bowlScale;
        const double rimH = c.rimHeightM * f;
        const double peakH = c.centralPeakM * f;
        const double ringH = c.peakRingM * f;

        double h = 0.0;
        double dhdrho = 0.0;

        if (rhoEff < 1.0) {
            const bool complex = (2.0 * R) >= 3200.0;
            if (!complex) {
                // Simple bowl crater: smooth parabolic cavity rising to rimH at rho = 1.
                const double t = rhoEff * rhoEff;
                h = -depth * (1.0 - t) + rimH * t * t;
                dhdrho = 2.0 * depth * rhoEff + 4.0 * rimH * t * rhoEff;
            } else {
                // Complex terraced crater: flat melt-sheet floor, steep slumped inner wall, raised rim.
                const double wallT = smooth01(0.62, 1.0, rhoEff);
                const double dWall = (rhoEff > 0.62 && rhoEff < 1.0)
                    ? (6.0 * ((rhoEff - 0.62) / 0.38) * (1.0 - (rhoEff - 0.62) / 0.38) / 0.38)
                    : 0.0;
                // Subtle slump terrace bench halfway up the inner crater wall.
                const double terrArg = std::clamp((rhoEff - 0.65) / 0.35, 0.0, 1.0) * 2.0 * std::numbers::pi;
                const double terrEnv = smooth01(0.65, 0.78, rhoEff) * (1.0 - smooth01(0.92, 1.0, rhoEff));
                const double terrace = 0.06 * depth * exact::sin(terrArg);
                h = -depth * (1.0 - wallT) + rimH * wallT + terrace * terrEnv;
                dhdrho = (depth + rimH) * dWall + 0.06 * depth * exact::cos(terrArg) * (2.0 * std::numbers::pi / 0.35) * terrEnv;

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
            out.ejecta = std::max(out.ejecta, smooth01(0.82, 1.0, rhoEff) * c.freshness * reachEnv);
        } else {
            // Raised structural rim decaying smoothly into Housen et al. (1983) rho^-3 ejecta blanket.
            const double taper = 1.0 - smooth01(2.2, 3.1, rhoEff);
            const double dTaper = (rhoEff > 2.2 && rhoEff < 3.1)
                ? (-6.0 * ((rhoEff - 2.2) / 0.9) * (1.0 - (rhoEff - 2.2) / 0.9) / 0.9)
                : 0.0;
            const double invRho3 = 1.0 / (rhoEff * rhoEff * rhoEff);
            h = rimH * invRho3 * taper;
            dhdrho = rimH * ((-3.0 * invRho3 / rhoEff) * taper + invRho3 * dTaper);
            out.ejecta = std::max(out.ejecta, invRho3 * taper * c.freshness * reachEnv);
        }

        const double hEnv = h * reachEnv;
        const double dhdr = (dhdrho * (invJitter / R)) * reachEnv + h * dReachDr;
        out.offset += hEnv;
        if (tangLen > 1e-12) {
            out.grad = out.grad + radDir * dhdr;
        }

        const double score = (rho < 1.0 ? 2.0 : 1.0) * (1.0 - std::min(1.0, rho / 3.1)) * c.freshness;
        if (score > bestScore) {
            bestScore = score;
            out.dominant = &c;
        }
    }
    return out;
}

std::vector<ImpactEvent> activeImpactEvents(const SpherePlanet& planet, double calendarSeconds) {
    std::vector<ImpactEvent> events;
    if (!planet.grid || !std::isfinite(calendarSeconds) || std::abs(calendarSeconds) > 1.0e15) return events;

    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double flux = planetaryImpactFlux(planet.time);
    // Present-day Earth gets frequent bright bolides (Brown et al. 2002); Hadean/LHB gets dramatic bombardment rate.
    const int slots = std::clamp(int(std::ceil(1.0 + 0.55 * exact::log10(std::max(1.0, flux)))), 1, 4);
    const double probPerSlot = std::clamp(0.14 + 0.08 * exact::log10(std::max(1.0, flux)), 0.14, 0.55);

    const int64_t baseWin = int64_t(std::floor(calendarSeconds / kLiveWindowSec));
    for (int64_t w = baseWin - 1; w <= baseWin; ++w) {
        for (int s = 0; s < slots; ++s) {
            const uint64_t key = planet.seed
                               ^ (uint64_t(w) * 0x517cc1b727220a95ULL)
                               ^ (uint64_t(s) * 0x9e3779b97f4a7c15ULL)
                               ^ 0x424f4c494445ULL;
            if (unitHash(key ^ 0x11ULL) >= probPerSlot) continue;

            const double startSec = double(w) * kLiveWindowSec + unitHash(key ^ 0x22ULL) * kLiveWindowSec;
            // Brown et al. (2002) power law: log10 N(>E) ~ -0.90 log10(E) -> small Chelyabinsk-class airbursts common,
            // rare Tunguska/Barringer-class events on tail (scaled gently by planetary epoch flux).
            const double uE = std::max(1e-4, unitHash(key ^ 0x33ULL));
            const double epochBoost = 1.0 + 0.45 * exact::log10(std::max(1.0, flux));
            const double diamM = std::clamp(1.6 * epochBoost * exact::pow(uE, -0.37), 1.5, 160.0);
            const double velKmS = 13.5 + 22.0 * unitHash(key ^ 0x44ULL);
            const double sinSq = std::clamp(unitHash(key ^ 0x55ULL), 0.10, 1.0);
            const double angleDeg = exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double uKind = unitHash(key ^ 0x66ULL);
            const ImpactorKind kind = uKind < 0.78 ? ImpactorKind::Stony : (uKind < 0.90 ? ImpactorKind::Iron : ImpactorKind::Comet);

            const CraterScaling sc = computeImpactScaling(diamM, velKmS, angleDeg, kind);
            const double durSec = std::clamp(1800.0 + 900.0 * exact::log10(std::max(1.0, sc.tntKilotons + 1.0)), 1800.0, 5400.0);
            const double age = calendarSeconds - startSec;
            if (age < 0.0 || age > durSec) continue;

            const Vec3 dir = randomSphereDir(key ^ 0x77ULL);
            const Vec3 rawEntry = randomSphereDir(key ^ 0x88ULL);
            // Ensure incoming trajectory arrives from above the local horizon (dot(entryDir, dir) > 0.15).
            const Vec3 entry = dot(rawEntry, dir) > 0.15 ? rawEntry : normalized(rawEntry + dir * 1.15);
            const int32_t cell = locateCell(grid, dir);
            const bool wet = planet.surfaceWater > 0.0 && planet.oceanWet.size() == n && planet.oceanWet[size_t(cell)] != 0;

            ImpactEvent ev{};
            ev.id = scramble(key);
            ev.unitDir = dir;
            ev.entryDir = entry;
            ev.startSeconds = startSec;
            ev.durationSec = durSec;
            ev.kind = kind;
            ev.diameterM = diamM;
            ev.velocityKmS = velKmS;
            ev.energyJoules = sc.energyJoules;
            ev.tntKilotons = sc.tntKilotons;
            ev.airburstAltM = sc.airburst ? sc.airburstAltM : 0.0;
            ev.craterDiameterM = sc.airburst ? 0.0 : sc.finalDiameterM;
            ev.overOcean = wet;
            events.push_back(ev);
        }
    }
    return events;
}

ImpactLocalEffect impactEffectAt(const std::vector<ImpactEvent>& events, Vec3 observerUnitDir, double calendarSeconds) {
    ImpactLocalEffect out{};
    if (events.empty() || !std::isfinite(calendarSeconds)) return out;
    const Vec3 u = normalized(observerUnitDir);
    constexpr double kSoundMs = 340.0;
    constexpr double kMaxVisibleKm = 1200.0;

    for (const ImpactEvent& ev : events) {
        const double ang = exact::acos(std::clamp(dot(u, ev.unitDir), -1.0, 1.0));
        const double groundDistM = ang * PlanetRadius;
        const double distKm = groundDistM * 0.001;
        if (distKm < out.nearestKm) {
            out.nearestKm = distKm;
            out.nearestKt = ev.tntKilotons;
        }
        if (distKm > kMaxVisibleKm) continue;

        const double slantM = std::sqrt(groundDistM * groundDistM + ev.airburstAltM * ev.airburstAltM);
        const double tau = calendarSeconds - ev.startSeconds;
        if (tau < 0.0 || tau > ev.durationSec) continue;

        // 1. Optical bolide / airburst flash (blinding Chelyabinsk-style pulse over first ~6 s).
        if (tau <= 8.0) {
            const double attack = smooth01(0.0, 0.35, tau);
            const double decay = exact::exp(-tau / 1.85);
            const double yieldScale = std::clamp(0.28 + 0.24 * exact::log10(std::max(1.0, ev.tntKilotons * 10.0)), 0.15, 1.25);
            const double distFade = 1.0 / (1.0 + exact::pow(slantM / 85000.0, 1.6));
            const double flash = std::clamp(attack * decay * yieldScale * distFade, 0.0, 1.0);
            if (flash > out.flashIntensity) {
                out.flashIntensity = flash;
                const Vec3 burstPos = ev.unitDir * (PlanetRadius + ev.airburstAltM);
                const Vec3 obsPos = u * PlanetRadius;
                const Vec3 delta = burstPos - obsPos;
                out.flashDirEcef = length(delta) >= 1.0 ? normalized(delta) : u;
            }
        }

        // 2. Acoustic shockwave / airblast arrival at sound speed (Glasstone & Dolan 1977 / Collins et al. 2005).
        const double arrivalSec = slantM / kSoundMs;
        const double blastTau = tau - arrivalSec;
        if (blastTau >= 0.0 && blastTau <= 18.0 && slantM < 600000.0) {
            // Collins et al. (2005) eq. 54 scaled distance r_1 = r / (E_kt)^(1/3).
            const double rScaled = std::max(50.0, slantM) / exact::cbrt(std::max(0.01, ev.tntKilotons));
            // Empirical Glasstone-Dolan fit: p_x ~ 75000 Pa at r_x = 290 m/kt^(1/3), decaying as 1/r -> 1/r^1.3.
            const double rx = 290.0;
            const double peakPa = std::clamp(75000.0 * (rx / (4.0 * rScaled)) * (1.0 + 3.0 * exact::pow(rx / rScaled, 1.3)), 0.0, 2.0e5);
            const double env = smooth01(0.0, 0.18, blastTau) * exact::exp(-blastTau / 3.2);
            const double curPa = peakPa * env;
            if (curPa > out.blastOverpressurePa) {
                out.blastOverpressurePa = curPa;
                // Perceptible window rattle starts ~100 Pa, strong ground/air jolt above ~3500 Pa.
                out.shakeIntensity = std::clamp(std::sqrt(std::max(0.0, curPa - 40.0) / 8000.0), 0.0, 1.0);
                if (curPa >= 150.0 && blastTau <= 1.2) {
                    out.boomEventId = ev.id;
                    out.boomPeakPa = peakPa;
                }
            }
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
        const double distKm = exact::acos(std::clamp(dot(u, c.unitDir), -1.0, 1.0)) * PlanetRadius * 0.001;
        if (distKm < sum.nearestCraterKm) {
            sum.nearestCraterKm = distKm;
            sum.nearestCraterDiamKm = (2.0 * c.radiusM) * 0.001;
            sum.nearestCraterAgeMyr = std::max(0.0, planet.time - c.formedAtYears) * 1.0e-6;
            sum.nearestCraterFreshness = c.freshness;
            sum.insideCrater = distKm <= (c.radiusM * 0.00115);
        }
    }
    return sum;
}

} // namespace derivean::sim
