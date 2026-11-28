// Cohesive 3D ECEF spherical world query, continuous stepper and terrain voxel sampler (~288 lines).
#include "sphere/fn/SphereQuery.hpp"

#include "astronomy/fn/Sky.hpp"
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double GravityAccel = 9.81;

// Multi-octave 3D ridged + smooth spherical relief in ℝ³ (completely seam-free across all of S²).
// Scales gently at coastlines so bays, peninsulas & nearshore islets match between 3D globe and surface voxels.
double detailRelief(uint64_t seed, Vec3 unitDir, double macroAboveSea, double orogenWeight) {
    const double coastalBand = std::exp(-std::pow(macroAboveSea / 950.0, 2.0));
    const double landFactor = std::clamp((macroAboveSea + 260.0) / 480.0, 0.0, 1.0);
    const double mtnFactor = std::clamp(macroAboveSea / 1400.0, 0.0, 1.5) * (0.85 + 0.50 * orogenWeight);
    const auto n3 = [&](uint64_t s, double freq) {
        return gradientNoise3(s, unitDir.x * freq, unitDir.y * freq, unitDir.z * freq);
    };
    // Regional coastal & tectonic indentation (wavelengths ~180 km -> ~45 km) breaks up 110 km mesh linearity!
    const double c0 = n3(seed ^ 0x0a1bULL, 42.0);
    const double c1 = n3(seed ^ 0x0c3dULL, 96.0);
    const double coastIndent = (c0 * 240.0 + c1 * 115.0) * std::max(coastalBand, 0.45 * landFactor);

    const double r1 = 1.0 - std::abs(n3(seed ^ 0x1111ULL, 160.0));
    const double r2 = 1.0 - std::abs(n3(seed ^ 0x2222ULL, 520.0));
    const double h3 = n3(seed ^ 0x3333ULL, 2100.0);
    const double h4 = n3(seed ^ 0x4444ULL, 10500.0);
    const double h5 = n3(seed ^ 0x5555ULL, 52000.0);
    const double h6 = n3(seed ^ 0x6666ULL, 220000.0);
    const double ridges = (r1 * r1 * 380.0 + r2 * r2 * 140.0) * mtnFactor;
    const double hills = (h3 * 65.0 + h4 * 18.0 + h5 * 4.2 + h6 * 0.9) * (0.15 + 0.85 * landFactor);
    return coastIndent + ridges + hills;
}

} // namespace

SphereTerrainColumn sampleSphereTerrain(const SpherePlanet& planet, Vec3 unitDir, int32_t* cellHint) {
    const Vec3 u = normalized(unitDir);
    const IcoGrid& grid = *planet.grid;
    const TriangleSample tri = locateTriangle(grid, u, cellHint ? *cellHint : -1);
    if (cellHint) *cellHint = tri.v[0];

    const double macroElev = sampleField(planet.elevation, tri);
    const double geotherm = sampleField(planet.geotherm, tri);
    const double digFloor = sampleField(planet.digFloor, tri);
    const double meanTemp = sampleField(planet.temperature, tri);
    const double meanPrec = sampleField(planet.precipitation, tri);
    const double magma = sampleField(planet.magmaShare, tri);

    const Basement base = planet.basement[size_t(tri.v[0])];
    const auto isOrogen = [&](int32_t v) {
        const Basement b = planet.basement[size_t(v)];
        return (b == Basement::Orogen || b == Basement::Arc) ? 1.0 : 0.0;
    };
    const double orogenWeight = tri.w[0] * isOrogen(tri.v[0]) + tri.w[1] * isOrogen(tri.v[1]) + tri.w[2] * isOrogen(tri.v[2]);
    const double aboveSea = planet.surfaceWater > 0.0 ? (macroElev - planet.seaLevel) : (macroElev + 4000.0);
    const double relief = detailRelief(planet.seed, u, aboveSea, orogenWeight);

    const double ground = macroElev + relief;
    const double relSea = planet.surfaceWater > 0.0 ? (ground - planet.seaLevel) : (ground + 4000.0);
    const double localTemp = meanTemp - 0.0065 * std::max(0.0, relief);
    const double warp = 35.0 * gradientNoise3(planet.seed ^ 0x7777ULL, u.x * 16000.0, u.y * 16000.0, u.z * 16000.0);
    const double cover = magma > 0.35 ? 1.2
                       : relSea < -2.0 ? 1.5
                       : relSea < 4.5  ? 2.2
                       : (localTemp < 271.0 ? 1.8 : std::clamp(2.4 - relSea / 1600.0, 0.3, 2.5));

    Material surf = Material::Soil;
    if (magma > 0.35) {
        // Molten Hadean magma ocean & active rifts: glowing Magma lakes & fissures amid dark cooling Basalt crust.
        const double fissure = std::abs(gradientNoise3(planet.seed ^ 0x1a7aULL, u.x * 14000.0, u.y * 14000.0, u.z * 14000.0));
        const double lake = gradientNoise3(planet.seed ^ 0x2b8bULL, u.x * 2200.0, u.y * 2200.0, u.z * 2200.0);
        const double moltenThreshold = 0.25 + 0.55 * std::clamp((magma - 0.35) / 0.65, 0.0, 1.0);
        surf = (fissure < 0.24 * moltenThreshold || lake < (moltenThreshold * 1.15 - 0.55)) ? Material::Magma : Material::Basalt;
    } else if (relSea <= 0.0) {
        surf = relSea > -18.0 ? Material::Sand : Material::Silt;
    } else if (localTemp < 267.0 || (localTemp < 273.5 && relSea > 1800.0)) {
        surf = relSea > 2600.0 ? Material::Ice : Material::Snow;
    } else if (relSea < 4.0) {
        surf = Material::Sand;
    } else if (meanPrec < 0.42) {
        surf = Material::Sand;
    } else if (relSea > 1500.0) {
        surf = Material::Gravel;
    } else if (meanPrec > 0.95) {
        surf = Material::Moss;
    }

    return {ground, ground - cover, cover, planet.seaLevel, geotherm, digFloor, surf, base, warp};
}

Material sphereSolidAt(const SpherePlanet& planet, const SphereTerrainColumn& col, Vec3 u, double altitude) {
    if (altitude > col.ground) return Material::Air;
    const double depth = col.ground - altitude;
    if (depth >= col.digFloor) return Material::Peridotite;
    if (depth < col.cover) return col.surface;

    const double bedDepth = depth + col.strataWarp;
    if (col.basement == Basement::Primordial) return depth < 4.0 ? Material::Basalt : Material::Magma;
    if (col.basement == Basement::Oceanic) return bedDepth < 40.0 ? Material::PillowLava : Material::Basalt;
    if (col.basement == Basement::Arc) return std::fmod(std::abs(bedDepth), 45.0) < 16.0 ? Material::Tuff : Material::Andesite;

    if (bedDepth < 140.0) {
        const double band = std::fmod(std::abs(bedDepth), 48.0);
        if (band < 16.0) return Material::Sandstone;
        if (band < 34.0) {
            if (altitude > col.seaLevel + 4.0 && depth > 5.0) {
                const double cave = gradientNoise3(planet.seed ^ 0xca7eULL, u.x * 180000.0, u.y * 180000.0, u.z * 180000.0 + altitude * 0.045);
                if (cave > 0.58) return Material::Air;
            }
            return Material::Limestone;
        }
        return Material::Shale;
    }
    const double vein = gradientNoise3(planet.seed ^ 0x0e5eULL, u.x * 240000.0, u.y * 240000.0, u.z * 240000.0 + altitude * 0.08);
    if (vein > 0.68) return Material::OreVein;
    return col.basement == Basement::Orogen ? Material::Gneiss : Material::Granite;
}

SphereWorld makeSphereWorld(uint64_t seed, double ageYears, int icoLevel, int spectralT, Workers* workers) {
    SphereWorld world;
    world.planet = evolveSpherePlanet(seed, ageYears, icoLevel, workers);
    world.air = makeSpectralAir(world.planet, spectralT);
    world.instant = Instant{ageYears, 86400.0 * 172.0};
    world.sky = skyAt(world.instant);
    for (int s = 0; s < 8; ++s) {
        stepSpectralAir(world.air, world.planet, world.instant, 6.0 * 3600.0);
        world.instant.seconds += 6.0 * 3600.0;
    }
    world.air.timeSeconds = world.instant.seconds;
    world.sky = skyAt(world.instant);
    return world;
}

bool advanceSphereWorld(SphereWorld& world, double calendarSeconds) {
    constexpr double SecondsPerYear = 365.2422 * 86400.0;
    const double prev = world.instant.seconds;
    const double target = std::max(prev, calendarSeconds);
    world.instant.seconds = target;
    world.sky = skyAt(world.instant);
    bool geologyChanged = false;
    const double dtYears = (target - prev) / SecondsPerYear;
    if (dtYears > 0.0 && stepSpherePlanet(world.planet, dtYears)) {
        syncSpectralAirSurface(world.air, world.planet);
        geologyChanged = true;
    }
    const double lag = target - world.air.timeSeconds;
    if (lag >= 900.0) {
        const int steps = std::min(12, std::max(1, int(std::ceil(lag / 3600.0))));
        const double stepDt = std::min(lag / double(steps), 3600.0);
        Instant sub{world.instant.age, world.air.timeSeconds};
        for (int s = 0; s < steps; ++s) {
            stepSpectralAir(world.air, world.planet, sub, stepDt);
            sub.seconds += stepDt;
        }
        world.air.timeSeconds = target;
    }
    return geologyChanged;
}

Vec3 findSphereSpawn(const SphereWorld& world) {
    const SpherePlanet& planet = world.planet;
    const IcoGrid& grid = *planet.grid;
    int32_t best = 0;
    double bestScore = -1e30;
    const bool hasOcean = planet.surfaceWater > 0.0;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const double lat = std::abs(grid.centre[size_t(c)].z);
        if (!hasOcean) {
            // Hadean magma ocean: spawn over a hot glowing magma field near the equator/mid-latitudes.
            const double magma = double(planet.magmaShare[size_t(c)]);
            const double score = magma * 1200.0 - std::abs(lat - 0.35) * 400.0;
            if (score > bestScore) bestScore = score, best = c;
            continue;
        }
        const double h = double(planet.elevation[size_t(c)]) - planet.seaLevel;
        if (h < 35.0 || h > 900.0) continue;
        bool nearSea = false;
        double maxDiff = 0;
        const uint8_t deg = grid.degree[size_t(c)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(c)][k];
            const double nh = double(planet.elevation[size_t(nb)]) - planet.seaLevel;
            if (nh <= 0) nearSea = true;
            maxDiff = std::max(maxDiff, std::abs(nh - h));
        }
        const double score = (nearSea ? 600.0 : 0.0) + std::min(maxDiff, 900.0) - std::abs(lat - 0.55) * 800.0;
        if (score > bestScore) bestScore = score, best = c;
    }
    return grid.centre[size_t(best)];
}

SphereSample sampleSphereSurface(const SphereWorld& world, Vec3 unitDir, int32_t* cellHint) {
    const Vec3 u = normalized(unitDir);
    const SphereTerrainColumn col = sampleSphereTerrain(world.planet, u, cellHint);
    return sampleSphere(world, u * (PlanetRadius + col.ground), cellHint);
}

SphereSample sampleSphere(const SphereWorld& world, Vec3 ecefPos, int32_t* cellHint) {
    const double r = length(ecefPos);
    const Vec3 u = r > 1e-12 ? ecefPos * (1.0 / r) : Vec3{0, 0, 1};
    const double altitude = r - PlanetRadius;
    const SphereTerrainColumn col = sampleSphereTerrain(world.planet, u, cellHint);
    const double airBase = world.planet.surfaceWater > 0.0 ? world.planet.seaLevel : -4000.0;
    const AirSample air = sampleSpectralAir(world.air, u, std::max(0.0, altitude - airBase));
    const Vec3 sunDir = normalized(world.sky.sun);
    const Vec3 moonDir = normalized(world.sky.moon);
    const double sunDistAU = length(world.sky.sun) / 1.495978707e11;
    const double cosZ = std::max(0.0, dot(u, sunDir));

    SphereSample s;
    s.unitDir = u;
    s.altitude = altitude;
    s.latitude = std::asin(std::clamp(u.z, -1.0, 1.0));
    s.longitude = std::atan2(u.y, u.x);
    s.groundHeight = col.ground;
    s.rockHeight = col.rock;
    s.seaLevel = world.planet.seaLevel;
    s.waterDepth = std::max(0.0, world.planet.seaLevel - col.ground);
    s.geotherm = col.geotherm;
    s.digFloor = col.digFloor;
    s.surface = col.surface;
    s.basement = col.basement;
    const int32_t cell = locateCell(*world.planet.grid, u, cellHint ? *cellHint : -1);
    s.plateVelocity = world.planet.velocity[size_t(cell)];
    s.divergence = double(world.planet.divergence[size_t(cell)]);
    s.mantleTemp = sampleMantleAt(world.planet.mantle, u).temp;
    s.magmaShare = double(world.planet.magmaShare[size_t(cell)]);
    s.dayHours = world.planet.mantle.dayHours;
    s.material = altitude > col.ground
        ? (altitude <= world.planet.seaLevel ? Material::Water : Material::Air)
        : sphereSolidAt(world.planet, col, u, altitude);

    s.wind = air.wind;
    s.temperature = air.temperature;
    s.pressure = air.pressure;
    s.humidity = air.humidity;
    s.precipitation = air.precipitation;
    s.snowShare = air.snowShare;
    s.cloudCover = air.cloudCover;
    s.dust = air.dust;
    s.salinity = altitude <= world.planet.seaLevel ? world.planet.salinity : 0.0;

    s.gravity = u * (-GravityAccel);
    s.sunDir = sunDir;
    s.moonDir = moonDir;
    s.solarIrradiance = 1361.0 * world.sky.deep.luminosity * cosZ / std::max(0.5, sunDistAU * sunDistAU);
    return s;
}

void sampleSphereBlock(const SpherePlanet& planet, const TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, Material* out) {
    int32_t hint = -1;
    for (int z = 0; z < countZ; ++z) {
        const double lz = originZ + (double(z) + 0.5) * step;
        for (int x = 0; x < countX; ++x) {
            const double lx = originX + (double(x) + 0.5) * step;
            const Vec3 u = normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
            const SphereTerrainColumn col = sampleSphereTerrain(planet, u, &hint);
            for (int y = 0; y < countY; ++y) {
                const double alt = originY + (double(y) + 0.5) * step;
                out[(size_t(y) * size_t(countZ) + size_t(z)) * size_t(countX) + size_t(x)] =
                    sphereSolidAt(planet, col, u, alt);
            }
        }
    }
}

void sampleSphereBlock(const SphereWorld& world, const TangentAnchor& anchor,
                       double originX, double originY, double originZ, double step,
                       int countX, int countY, int countZ, Material* out) {
    sampleSphereBlock(world.planet, anchor, originX, originY, originZ, step, countX, countY, countZ, out);
}

} // namespace derivean::sim
