#include "weather/fn/StormSystems.hpp"

#include "core/fn/Exact.hpp"
#include "core/type/Vec.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::weather {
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
            c.radiusMax = 135000.0 + 55000.0 * nextUnit(air.stormRng);
            c.radiusOuter = 1050000.0 + 420000.0 * nextUnit(air.stormRng);
            c.maxWind = 44.0 + 22.0 * nextUnit(air.stormRng);
            c.coreDropPa = 4800.0 + 2800.0 * nextUnit(air.stormRng);
            c.lifetime = (5.5 + 4.5 * nextUnit(air.stormRng)) * 86400.0;
            c.arms = nextUnit(air.stormRng) < 0.55 ? 2 : 3;
            c.frontAngle = 0.0;
        } else if (kind == StormKind::Extratropical) {
            c.radiusMax = 280000.0 + 140000.0 * nextUnit(air.stormRng);
            c.radiusOuter = 1550000.0 + 520000.0 * nextUnit(air.stormRng);
            c.maxWind = 22.0 + 13.0 * nextUnit(air.stormRng);
            c.coreDropPa = 2400.0 + 1800.0 * nextUnit(air.stormRng);
            c.lifetime = (4.5 + 3.5 * nextUnit(air.stormRng)) * 86400.0;
            c.arms = 1;
            c.frontAngle = (nextUnit(air.stormRng) - 0.5) * 0.55;
        } else {
            c.radiusMax = 75000.0 + 40000.0 * nextUnit(air.stormRng);
            c.radiusOuter = 360000.0 + 180000.0 * nextUnit(air.stormRng);
            c.maxWind = 26.0 + 18.0 * nextUnit(air.stormRng);
            c.coreDropPa = 1200.0 + 1100.0 * nextUnit(air.stormRng);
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

} // namespace derivean::weather
