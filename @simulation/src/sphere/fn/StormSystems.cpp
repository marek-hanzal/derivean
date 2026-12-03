// Cohesive Lagrangian hurricane, extratropical comma cyclone & severe supercell dynamics (442 lines).
#include "sphere/fn/StormSystems.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Noise.hpp"
#include "core/type/Vec.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/constant/Weather.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr int TargetHurricanes = 4;
constexpr int TargetExtratropical = 6;
constexpr int TargetSupercells = 6;

uint64_t splitMix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

double nextUnit(uint64_t& rng) {
    rng = splitMix64(rng);
    return double(rng >> 11) * (1.0 / 9007199254740992.0);
}

// Fast nearest-grid lookup on SpectralBasis for storm genesis & steering checks.
size_t nearestGridIdx(const spectral::SpectralBasis& b, geometry::Vec3 u) {
    const double lat = core::exact::asin(std::clamp(u.z, -1.0, 1.0));
    double lon = core::exact::atan2(u.y, u.x);
    if (lon < 0.0) lon += 2.0 * std::numbers::pi;
    const int i = int(std::floor(lon * double(b.nLon) / (2.0 * std::numbers::pi))) % b.nLon;
    int lo = 0, hi = b.nLat - 1;
    while (hi - lo > 1) {
        const int mid = (lo + hi) >> 1;
        if (b.lat[size_t(mid)] >= lat) lo = mid;
        else hi = mid;
    }
    const int j = std::abs(b.lat[size_t(lo)] - lat) <= std::abs(b.lat[size_t(hi)] - lat) ? lo : hi;
    return size_t(j) * size_t(b.nLon) + size_t(i);
}

bool farFromStorms(const std::vector<StormCell>& storms, geometry::Vec3 cand, double minDistKm) {
    const double cosLimit = core::exact::cos((minDistKm * 1000.0) / geometry::PlanetRadius);
    for (const auto& s : storms) {
        if (dot(s.center, cand) > cosLimit) return false;
    }
    return true;
}

// Environmental T42 steering wind + physical Coriolis beta-drift in ECEF tangent m/s at `center`.
geometry::Vec3 computeSteerVel(const SpectralAir& air, StormKind kind, geometry::Vec3 center) {
    const size_t idx = nearestGridIdx(air.basis, center);
    const double hemi = center.z >= 0.0 ? 1.0 : -1.0;
    double steerE = air.eastWind[idx] * 0.72;
    double steerN = air.northWind[idx] * 0.72;
    if (kind == StormKind::Hurricane) {
        const double absLat = std::abs(core::exact::asin(std::clamp(center.z, -1.0, 1.0)));
        // Trade-wind westward drift in tropics transitioning to poleward-eastward recurvature past 28°.
        const double recurve = core::smoothstep(0.36, 0.56, absLat);
        steerE += (-4.6 * (1.0 - recurve) + 7.2 * recurve);
        steerN += hemi * (1.9 + 1.4 * recurve);
    } else if (kind == StormKind::Extratropical) {
        steerE += 8.5;
        steerN += hemi * 1.1;
    } else {
        steerE += 4.5;
    }
    const geometry::SurfaceFrame frame = geometry::geographicFrame(center);
    return frame.first * steerE + frame.second * steerN;
}

// Thermodynamic intensity relaxation target & rate (Emanuel 1986 WISHE; DREV-017).
std::pair<double, double> computeIntensityDynamics(const SpectralAir& air, const StormCell& s) {
    const size_t idx = nearestGridIdx(air.basis, s.center);
    const double nonOceanShare = air.landMask[idx];
    const double land = air.landMask[idx] - air.lakeCover[idx];
    const double tempC = air.temperature[idx] - 273.15;
    const double lifeFrac = s.age / std::max(1.0, s.lifetime);
    if (s.kind == StormKind::Hurricane) {
        const double cap = vapourCapacity(air.temperature[idx]);
        const double rh = std::clamp(air.moisture[idx] / std::max(0.1, cap), 0.0, 1.0);
        const double tempFuel = std::clamp((tempC - 23.5) / 5.5, 0.0, 1.0);
        const double moistFuel = std::clamp((rh - 0.50) / 0.30, 0.0, 1.0);
        const double fuel = tempFuel * moistFuel;
        const bool warmMoistOcean = (nonOceanShare < 0.35 && fuel > 0.12 && std::abs(s.center.z) < 0.58);
        if (warmMoistOcean && lifeFrac < 0.80) {
            return {std::clamp(0.45 + 0.55 * fuel, 0.45, 1.0), 1.0 / (1.2 * 86400.0)};
        }
        return {0.0, nonOceanShare > 0.45 ? (1.0 / (0.85 * 86400.0)) : (1.0 / (1.5 * 86400.0))};
    }
    if (s.kind == StormKind::Extratropical) {
        const double target = lifeFrac < 0.70
            ? core::exact::sin(std::clamp(lifeFrac / 0.70, 0.0, 1.0) * std::numbers::pi * 0.82 + 0.18)
            : 0.0;
        return {target, 1.0 / (1.2 * 86400.0)};
    }
    const double rh = std::clamp(air.moisture[idx] / std::max(0.1, vapourCapacity(air.temperature[idx])), 0.0, 1.0);
    const double target = (land > 0.4 && tempC > 12.0 && rh > 0.42 && lifeFrac < 0.74) ? 0.98 : 0.0;
    return {target, 1.0 / (0.25 * 86400.0)};
}

bool trySpawnStorm(SpectralAir& air, const planet::Planet& planet, StormKind kind, bool mature, double spawnTime) {
    if (planet.ocean.surfaceWater <= 0.0) return false;
    const spectral::SpectralBasis& b = air.basis;
    const double minSepKm = kind == StormKind::Extratropical ? 2600.0 : (kind == StormKind::Hurricane ? 2200.0 : 1400.0);

    for (int attempt = 0; attempt < 96; ++attempt) {
        const double lon = nextUnit(air.stormRng) * 2.0 * std::numbers::pi;
        double lat = 0.0;
        if (kind == StormKind::Hurricane) {
            const double hemi = nextUnit(air.stormRng) < 0.5 ? 1.0 : -1.0;
            lat = hemi * (0.16 + 0.30 * nextUnit(air.stormRng)); // 9°..26° tropical genesis belt
        } else if (kind == StormKind::Extratropical) {
            const double hemi = nextUnit(air.stormRng) < 0.5 ? 1.0 : -1.0;
            lat = hemi * (0.58 + 0.46 * nextUnit(air.stormRng)); // 33°..60° baroclinic storm tracks
        } else {
            lat = (nextUnit(air.stormRng) * 2.0 - 1.0) * 0.85; // -48°..+48° warm unstable continents
        }
        const double cosL = core::exact::cos(lat);
        const geometry::Vec3 u{cosL * core::exact::cos(lon), cosL * core::exact::sin(lon), core::exact::sin(lat)};
        if (!farFromStorms(air.storms, u, minSepKm)) continue;

        const size_t idx = nearestGridIdx(b, u);
        const double land = air.landMask[idx] - air.lakeCover[idx];
        const double nonOceanShare = air.landMask[idx];
        const double tempK = air.temperature[idx];
        const double tempC = tempK - 273.15;
        const double moist = air.moisture[idx];
        const double rh = std::clamp(moist / std::max(0.1, vapourCapacity(tempK)), 0.0, 1.0);
        const double windSpd = core::exact::hypot(air.eastWind[idx], air.northWind[idx]);
        const double absVort = idx < air.vorticity.size() ? std::abs(air.vorticity[idx]) : 0.0;
        const double cloud = idx < air.cloudCover.size() ? air.cloudCover[idx] : 0.0;
        // Physical tropical cyclone genesis (NOAA 2024, Emanuel 1986 WISHE): requires warm tropical ocean (>=24.5 C air),
        // deep column humidity (rh >= 0.56, >=14 kg/m²), wind, and non-zero pre-existing synoptic vorticity (DREV-024).
        if (kind == StormKind::Hurricane
            && (nonOceanShare > 0.25 || tempC < 24.5 || rh < 0.56 || moist < 14.0 || windSpd < 3.5 || absVort < 2.0e-6)) continue;
        if (kind == StormKind::Extratropical && (rh < 0.35 || moist < 3.0 || windSpd < 2.5)) continue;
        if (kind == StormKind::Supercell && (land < 0.50 || tempC < 12.0 || rh < 0.45 || moist < 6.0 || windSpd < 2.0 || cloud < 0.15)) continue;

        StormCell c;
        c.kind = kind;
        c.center = u;
        c.centerTime = spawnTime;
        c.steerVel = computeSteerVel(air, kind, u);
        c.seed = splitMix64(air.stormRng ^ 0x53544F524DULL);
        c.spinPhase = nextUnit(air.stormRng) * 2.0 * std::numbers::pi;
        if (kind == StormKind::Hurricane) {
            c.radiusMax = 135000.0 + 55000.0 * nextUnit(air.stormRng);      // 135..190 km eyewall (clear eye visible from orbit!)
            c.radiusOuter = 1050000.0 + 420000.0 * nextUnit(air.stormRng);  // 1050..1470 km sweeping spiral rainbands
            c.maxWind = 44.0 + 22.0 * nextUnit(air.stormRng);               // Cat 2..5 (44..66 m/s)
            c.coreDropPa = 4800.0 + 2800.0 * nextUnit(air.stormRng);        // -48..-76 hPa (938..966 hPa)
            c.lifetime = (5.5 + 4.5 * nextUnit(air.stormRng)) * 86400.0;
            c.arms = nextUnit(air.stormRng) < 0.55 ? 2 : 3;
            c.frontAngle = 0.0;
        } else if (kind == StormKind::Extratropical) {
            c.radiusMax = 280000.0 + 140000.0 * nextUnit(air.stormRng);
            c.radiusOuter = 1550000.0 + 520000.0 * nextUnit(air.stormRng);  // 1550..2070 km comma + sweeping cold front
            c.maxWind = 22.0 + 13.0 * nextUnit(air.stormRng);               // 22..35 m/s extratropical gale
            c.coreDropPa = 2400.0 + 1800.0 * nextUnit(air.stormRng);        // -24..-42 hPa (971..989 hPa)
            c.lifetime = (4.5 + 3.5 * nextUnit(air.stormRng)) * 86400.0;
            c.arms = 1;
            c.frontAngle = (nextUnit(air.stormRng) - 0.5) * 0.55;
        } else {
            c.radiusMax = 75000.0 + 40000.0 * nextUnit(air.stormRng);
            c.radiusOuter = 360000.0 + 180000.0 * nextUnit(air.stormRng);   // severe supercell + downwind anvil plume
            c.maxWind = 26.0 + 18.0 * nextUnit(air.stormRng);               // 26..44 m/s mesocyclone / tornado gust
            c.coreDropPa = 1200.0 + 1100.0 * nextUnit(air.stormRng);        // -12..-23 hPa mesolow
            c.lifetime = (0.8 + 1.2 * nextUnit(air.stormRng)) * 86400.0;
            c.arms = 1;
            c.frontAngle = core::exact::atan2(air.northWind[idx], air.eastWind[idx]);
        }
        c.age = mature ? c.lifetime * (0.20 + 0.35 * nextUnit(air.stormRng)) : 0.0;
        c.intensity = mature ? (0.76 + 0.24 * nextUnit(air.stormRng)) : 0.18;
        const auto [initTarget, initRate] = computeIntensityDynamics(air, c);
        c.intensityTarget = initTarget;
        c.intensityRate = initRate;
        air.storms.push_back(c);
        return true;
    }
    return false;
}

} // namespace

void initStormSystems(SpectralAir& air, const planet::Planet& planet) {
    air.storms.clear();
    air.stormRng = splitMix64(planet.seed ^ 0x485552524943414EULL);
    if (planet.ocean.surfaceWater <= 0.0) return;
    for (int i = 0; i < TargetHurricanes; ++i) trySpawnStorm(air, planet, StormKind::Hurricane, true, air.timeSeconds);
    for (int i = 0; i < TargetExtratropical; ++i) trySpawnStorm(air, planet, StormKind::Extratropical, true, air.timeSeconds);
    for (int i = 0; i < TargetSupercells; ++i) trySpawnStorm(air, planet, StormKind::Supercell, true, air.timeSeconds);
}

void stepStormSystems(SpectralAir& air, const planet::Planet& planet, double dt, double stepEndTime) {
    if (planet.ocean.surfaceWater <= 0.0 || dt <= 0.0) return;
    const spectral::SpectralBasis& b = air.basis;
    const bool hasEndTime = std::isfinite(stepEndTime);

    for (auto& s : air.storms) {
        // Advance using the committed steering velocity and intensity dynamics over [centerTime, centerTime + dt]
        // so sub-step tornado trajectory AND strength remain C0 continuous across coarse steps (DREV-017).
        const geometry::Vec3 stepVel = length(s.steerVel) > 1e-6 ? s.steerVel : computeSteerVel(air, s.kind, s.center);
        const auto [useTarget, useRate] = s.intensityRate > 0.0
            ? std::pair<double, double>{s.intensityTarget, s.intensityRate}
            : computeIntensityDynamics(air, s);
        s.center = normalized(s.center + stepVel * (dt / geometry::PlanetRadius));
        s.centerTime = hasEndTime ? stepEndTime : (s.centerTime + dt);
        s.steerVel = computeSteerVel(air, s.kind, s.center);

        const size_t idx = nearestGridIdx(b, s.center);
        const double hemi = s.center.z >= 0.0 ? 1.0 : -1.0;

        s.age += dt;
        const double spinRate = s.kind == StormKind::Hurricane ? 1.6e-4 : (s.kind == StormKind::Supercell ? 2.2e-4 : 5.5e-5);
        s.spinPhase = std::fmod(s.spinPhase + hemi * spinRate * (0.4 + 0.6 * s.intensity) * dt, 2.0 * std::numbers::pi);
        if (s.kind == StormKind::Supercell) {
            s.frontAngle = core::exact::atan2(air.northWind[idx] + 1.0, air.eastWind[idx] + 3.0);
        }
        s.intensity = std::clamp(s.intensity + (useTarget - s.intensity) * (1.0 - core::exact::exp(-dt * useRate)), 0.0, 1.0);
        const auto [nextTarget, nextRate] = computeIntensityDynamics(air, s);
        s.intensityTarget = nextTarget;
        s.intensityRate = nextRate;
    }

    air.storms.erase(
        std::remove_if(air.storms.begin(), air.storms.end(), [](const StormCell& s) {
            return s.age > s.lifetime * 1.15 || (s.age > 21600.0 && s.intensity < 0.07);
        }),
        air.storms.end());

    int nHurr = 0, nExtra = 0, nSuper = 0;
    for (const auto& s : air.storms) {
        if (s.kind == StormKind::Hurricane) ++nHurr;
        else if (s.kind == StormKind::Extratropical) ++nExtra;
        else ++nSuper;
    }
    const double nextTime = hasEndTime ? stepEndTime : (air.timeSeconds + dt);
    if (nHurr < TargetHurricanes) trySpawnStorm(air, planet, StormKind::Hurricane, false, nextTime);
    if (nExtra < TargetExtratropical) trySpawnStorm(air, planet, StormKind::Extratropical, false, nextTime);
    if (nSuper < TargetSupercells) trySpawnStorm(air, planet, StormKind::Supercell, false, nextTime);
}

StormContribution sampleStormSystems(const SpectralAir& air, geometry::Vec3 u) {
    StormContribution out;
    if (air.storms.empty()) return out;

    geometry::Vec3 wind{};
    double cloudNum = 0.0;
    double cloudDen = 0.0;

    for (const auto& s : air.storms) {
        if (s.intensity < 0.05) continue;
        const double cDot = dot(u, s.center);
        const double maxAng = s.radiusOuter / geometry::PlanetRadius;
        if (cDot < core::approx::cos(maxAng)) continue;

        const double ang = core::approx::acos(std::clamp(cDot, -1.0, 1.0));
        const double r = ang * geometry::PlanetRadius;
        if (r >= s.radiusOuter) continue;

        const geometry::SurfaceFrame cf = geometry::geographicFrame(s.center);
        const geometry::Vec3 delta = u - s.center * cDot;
        const double dx = dot(delta, cf.first) * geometry::PlanetRadius;  // East from storm center (m)
        const double dy = dot(delta, cf.second) * geometry::PlanetRadius; // North from storm center (m)
        const double rSafe = std::max(r, 1000.0);
        const double theta = core::approx::atan2(dy, dx);
        const double hemi = s.center.z >= 0.0 ? 1.0 : -1.0; // +1 NH (CCW), -1 SH (CW)
        const double outerFade = 1.0 - core::smoothstep(0.68 * s.radiusOuter, s.radiusOuter, r);
        const double rn = r / s.radiusMax;

        // Smooth Holland-like radial wind & pressure core profile.
        const double vMag = s.maxWind * s.intensity * (2.0 * rn / (1.0 + core::approx::pow(rn, 2.15))) * outerFade;
        const double pDrop = s.coreDropPa * s.intensity * core::approx::exp(-core::approx::pow(rn * 0.72, 1.15)) * outerFade;
        const double rx = dx / rSafe, ry = dy / rSafe;
        // Cyclonic tangential + 18° boundary-layer inward spiral convergence.
        const double tx = -hemi * ry, ty = hemi * rx;
        const double ux = tx * 0.95 - rx * 0.31;
        const double uy = ty * 0.95 - ry * 0.31;
        wind = wind + transport((cf.first * ux + cf.second * uy) * vMag, s.center, u);
        out.dPressurePa -= pDrop;
        out.vorticity += hemi * (vMag / std::max(s.radiusMax, 30000.0)) * core::approx::exp(-rn * 0.65);

        // Organic 3D spherical domain warp breaks mathematical symmetry so spiral arms & cold fronts look like
        // real GOES/Himawari satellite imagery instead of clean geometric pinwheels or boomerangs!
        const double wA = core::gradientNoise3(s.seed ^ 0x57415250ULL, u.x * 16.0, u.y * 16.0, u.z * 16.0);
        const double wB = core::gradientNoise3(s.seed ^ 0x57415251ULL, u.x * 34.0, u.y * 34.0, u.z * 34.0);
        const double wC = core::gradientNoise3(s.seed ^ 0x57415252ULL, u.x * 22.0 + 4.1, u.y * 22.0 - 2.7, u.z * 22.0 + 1.3);
        const double warpAng = 0.72 * wA + 0.34 * wB;
        const double warpRad = 1.0 + 0.28 * wC + 0.14 * wB;

        if (s.kind == StormKind::Hurricane) {
            // Asymmetric Central Dense Overcast (CDO) + clear sinking pinhole eye + ragged broken logarithmic feeder bands!
            const double rnW = rn * warpRad;
            const double eyeOpen = core::smoothstep(0.50, 0.82, s.intensity) * (1.0 - core::smoothstep(0.28, 0.65, rn));
            const double cdo = core::approx::exp(-core::approx::pow(rnW / 2.25, 1.85));
            const double ew = (rn - 1.05) / 0.58;
            const double eyewall = core::approx::exp(-ew * ew);
            const double logR = core::approx::log(std::max(rnW, 0.40));
            const double spiralArg = double(s.arms) * (theta + hemi * 2.15 * logR - s.spinPhase + warpAng * 0.85);
            const double armMask = core::smoothstep(0.18, 0.88, 0.5 + 0.5 * core::approx::cos(spiralArg) + 0.32 * wA);
            const double outerShield = (0.28 * cdo + 0.78 * armMask) * (1.0 - core::smoothstep(1.4, s.radiusOuter / s.radiusMax, rnW));
            const double cVal = std::clamp(std::max({cdo * 0.96, eyewall * 1.05, outerShield}) * (1.0 - 0.92 * eyeOpen), 0.0, 1.0);
            const double cW = std::clamp(std::max({eyeOpen * 0.96, cdo * 0.92, outerShield * 0.88}) * outerFade * s.intensity, 0.0, 0.98);
            cloudNum += cVal * cW;
            cloudDen += cW;
            const double rainPatch = std::clamp(0.55 + 0.65 * wB + 0.40 * wA, 0.0, 1.35);
            const double rainCore = eyewall * 28.0 * (0.75 + 0.35 * wB)
                                  + armMask * outerFade * core::approx::exp(-rn * 0.28) * 11.0 * rainPatch;
            out.precipMmH += rainCore * s.intensity * (1.0 - 0.96 * eyeOpen);
        } else if (s.kind == StormKind::Extratropical) {
            // Organic mid-latitude satellite comma: swirling comma head + warped trailing cold front + clear dry slot!
            const double eqY = -hemi * dy;
            double rotS = 0.0, rotC = 1.0;
            core::approx::sincos(s.frontAngle, rotS, rotC);
            const double fx = (dx * rotC - eqY * rotS) + (0.38 * wA + 0.18 * wB) * s.radiusMax;
            const double fy = (dx * rotS + eqY * rotC) + (0.32 * wC + 0.14 * wB) * s.radiusMax;
            const double commaHead = core::approx::exp(-core::approx::pow((r * warpRad) / (s.radiusMax * 2.15), 1.9));
            // Swirling hook at the head + bent arcing cold front extending equatorward & westward.
            const double frontCurveX = -0.32 * fy - 0.16 * (fy * fy) / std::max(1.0, s.radiusOuter);
            const double dFront = (fx - frontCurveX) / (s.radiusMax * (0.78 + 0.25 * wC));
            const double coldFront = core::smoothstep(-0.10 * s.radiusOuter, 0.18 * s.radiusOuter, fy)
                                   * (1.0 - core::smoothstep(0.58 * s.radiusOuter, 0.98 * s.radiusOuter, fy))
                                   * core::approx::exp(-dFront * dFront) * std::clamp(0.72 + 0.45 * wA, 0.2, 1.15);
            const double wfArg = (fy + 0.14 * fx) / (s.radiusMax * 0.95);
            const double warmFront = core::smoothstep(-0.08 * s.radiusOuter, 0.20 * s.radiusOuter, fx)
                                   * (1.0 - core::smoothstep(0.32 * s.radiusOuter, 0.66 * s.radiusOuter, fx))
                                   * core::approx::exp(-wfArg * wfArg);
            const double dsArg = (fx - frontCurveX + s.radiusMax * 1.25) / (s.radiusMax * 0.95);
            const double drySlot = core::smoothstep(0.06 * s.radiusOuter, 0.26 * s.radiusOuter, fy)
                                 * (1.0 - core::smoothstep(0.52 * s.radiusOuter, 0.88 * s.radiusOuter, fy))
                                 * core::approx::exp(-dsArg * dsArg);
            const double cCloud = std::clamp(std::max({commaHead * 0.96, coldFront * 0.92, warmFront * 0.84}), 0.0, 1.0);
            const double cW = std::clamp(std::max({commaHead * 0.88, coldFront * 0.84, warmFront * 0.72, drySlot * 0.76}) * outerFade * s.intensity, 0.0, 0.95);
            const double target = drySlot > cCloud ? 0.05 : cCloud;
            cloudNum += target * cW;
            cloudDen += cW;
            const double rainPatch = std::clamp(0.45 + 0.75 * wB + 0.45 * wC, 0.0, 1.3);
            out.precipMmH += (coldFront * 10.5 + commaHead * 5.2 + warmFront * 4.0) * rainPatch * s.intensity * outerFade;
        } else {
            // Continental severe supercell / tornado-capable mesocyclone + organic feathered downwind anvil!
            double sa = 0.0, ca = 1.0;
            core::approx::sincos(s.frontAngle, sa, ca);
            const double along = dx * ca + dy * sa + 0.28 * wA * s.radiusMax;
            const double across = -dx * sa + dy * ca + 0.34 * wC * s.radiusMax;
            const double coreArg = (r * warpRad) / (s.radiusMax * 1.20);
            const double core = core::approx::exp(-coreArg * coreArg);
            const double anvilArg = across / (s.radiusMax * (1.05 + 0.95 * std::max(0.0, along) / s.radiusOuter));
            const double anvil = core::smoothstep(-s.radiusMax * 0.5, s.radiusMax * 0.7, along)
                               * (1.0 - core::smoothstep(s.radiusOuter * 0.52, s.radiusOuter, along))
                               * core::approx::exp(-anvilArg * anvilArg);
            const double cVal = std::clamp(std::max(core, anvil * (0.78 + 0.25 * wB)), 0.0, 1.0);
            const double cW = std::clamp(cVal * outerFade * s.intensity * 0.95, 0.0, 0.96);
            cloudNum += cVal * cW;
            cloudDen += cW;
            out.precipMmH += core * 30.0 * (0.75 + 0.45 * wB) * s.intensity;
        }
    }

    const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
    out.dEast = dot(wind, frame.first);
    out.dNorth = dot(wind, frame.second);
    if (cloudDen > 1e-4) {
        out.cloudTarget = std::clamp(cloudNum / cloudDen, 0.0, 1.0);
        out.cloudWeight = std::clamp(cloudDen, 0.0, 0.98);
    }
    return out;
}

SupercellTornado sampleSupercellTornado(const StormCell& sc, double timeSeconds) {
    SupercellTornado out{};
    if (sc.kind != StormKind::Supercell) return out;
    // Extrapolate both center and intensity smoothly over [centerTime, centerTime + dt] for C0 continuity (DREV-017).
    const double extrapDt = std::clamp(timeSeconds - sc.centerTime, -7200.0, 7200.0);
    const double liveIntensity = (sc.intensityRate > 0.0 && extrapDt > 0.0)
        ? std::clamp(sc.intensity + (sc.intensityTarget - sc.intensity) * (1.0 - core::exact::exp(-extrapDt * sc.intensityRate)), 0.0, 1.0)
        : sc.intensity;
    if (liveIntensity <= 0.22) return out;

    const uint64_t baseH = splitMix64(sc.seed ^ 0x544F524E41444FULL);
    const double cyclePeriod = 260.0 + double((baseH >> 12) & 127ULL) * 1.5; // 260..450 s mesocyclone cycle
    const double activeDur = cyclePeriod * 0.85;
    const int64_t cycleIdx = int64_t(std::floor(timeSeconds / cyclePeriod));
    const double cyclePhase = timeSeconds - double(cycleIdx) * cyclePeriod;
    const double u = cyclePhase / std::max(activeDur, 30.0);
    if (u < 0.0 || u >= 1.0) return out;

    const uint64_t h = splitMix64(sc.seed ^ (uint64_t(cycleIdx) * 0x9E3779B97F4A7C15ULL + 0xBF58476D1CE4E5B9ULL));
    const double az = double(h & 1023ULL) * (2.0 * std::numbers::pi / 1024.0);
    const double offsetFrac = 0.05 + 0.22 * (double((h >> 10) & 511ULL) / 511.0);
    const double offsetM = std::min(sc.radiusMax * offsetFrac, 22000.0);
    // Keep drift bearing deterministic per tornado cycle instead of mutating on parent stepStormSystems ticks (DREV-017).
    const double baseBearing = double((baseH >> 20) & 1023ULL) * (2.0 * std::numbers::pi / 1024.0);
    const double driftAng = baseBearing + (double((h >> 19) & 511ULL) / 511.0 - 0.5) * 0.75;
    const double driftSpeed = 6.0 + double((h >> 28) & 63ULL) * 0.08;
    const double peakRadius = 18.0 + double((h >> 34) & 31ULL) * 0.55;

    const geometry::Vec3 liveCenter = length(sc.steerVel) > 1e-6
        ? normalized(sc.center + sc.steerVel * (extrapDt / geometry::PlanetRadius))
        : sc.center;

    const geometry::SurfaceFrame frame = geometry::geographicFrame(liveCenter);
    const geometry::Vec3 driftDir = frame.first * core::exact::cos(driftAng) + frame.second * core::exact::sin(driftAng);
    const geometry::Vec3 rightDir = frame.first * (-core::exact::sin(driftAng)) + frame.second * core::exact::cos(driftAng);
    const double alongM = driftSpeed * cyclePhase;
    const double meanderM = core::exact::sin(cyclePhase * 0.045 + double(cycleIdx) * 1.7) * 95.0;
    const geometry::Vec3 tangentM = frame.first * (core::exact::cos(az) * offsetM)
                        + frame.second * (core::exact::sin(az) * offsetM)
                        + driftDir * alongM
                        + rightDir * meanderM;

    const double genesisWall = core::smoothstep(0.0, 0.14, u);
    const double genesisDrop = core::smoothstep(0.04, 0.22, u);
    const double deathRope = core::smoothstep(0.75, 0.98, u);
    const double deathRetract = core::smoothstep(0.82, 0.97, u);
    const double deathWall = 1.0 - core::smoothstep(0.86, 1.00, u);
    const double stormScale = std::clamp((liveIntensity - 0.22) / 0.48, 0.0, 1.0);
    const double touchdown = std::clamp(genesisDrop * (1.0 - deathRetract), 0.0, 1.0);
    const double ropeOut = std::clamp(deathRope, 0.0, 1.0);
    const double strength = std::clamp(genesisWall * deathWall * stormScale, 0.0, 1.0);
    if (strength <= 1e-5) return out;

    out.active = true;
    out.unitPos = normalized(liveCenter * geometry::PlanetRadius + tangentM);
    out.strength = strength;
    out.touchdown = touchdown;
    out.ropeOut = ropeOut;
    out.radius = peakRadius * (0.45 + 0.55 * touchdown) * (1.0 - 0.60 * ropeOut);
    out.spinSign = liveCenter.z >= 0.0 ? 1.0 : -1.0;
    return out;
}

} // namespace derivean::sim
