#include "sphere/fn/SphereVolumetrics.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double ArchCellM = 1200.0; // ~1.2 km macro-cells on cube-sphere faces
constexpr double HalfSpanRad = 0.25 * std::numbers::pi; // +-45 deg per cube face
constexpr int64_t HalfCellsPerFace = 4170; // round((pi/4 * PlanetRadius) / 1200)

double smooth01(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

double hashUnit(uint64_t h) {
    return double((h >> 11) & ((1ULL << 53) - 1)) * (1.0 / double(1ULL << 53));
}

struct CubeCell {
    int face{};
    int64_t cx{};
    int64_t cz{};
};

// Projects unit vector onto one of 6 cube-sphere faces using bit-exact equal-angle atan2 coordinates (pole-safe).
CubeCell cubeCellOf(Vec3 u) {
    const double ax = std::abs(u.x), ay = std::abs(u.y), az = std::abs(u.z);
    int face = 0;
    double a = 0.0, b = 0.0, d = 1.0;
    if (ax >= ay && ax >= az) {
        face = u.x >= 0.0 ? 0 : 1;
        d = ax;
        a = u.x >= 0.0 ? u.y : -u.y;
        b = u.z;
    } else if (ay >= ax && ay >= az) {
        face = u.y >= 0.0 ? 2 : 3;
        d = ay;
        a = u.y >= 0.0 ? -u.x : u.x;
        b = u.z;
    } else {
        face = u.z >= 0.0 ? 4 : 5;
        d = az;
        a = u.x;
        b = u.z >= 0.0 ? u.y : -u.y;
    }
    const double invStep = double(HalfCellsPerFace) / HalfSpanRad;
    const int64_t cx = int64_t(std::floor(exact::atan2(a, d) * invStep));
    const int64_t cz = int64_t(std::floor(exact::atan2(b, d) * invStep));
    return {face, cx, cz};
}

Vec3 dirFromCubeFace(int face, double fx, double fz) {
    const double step = HalfSpanRad / double(HalfCellsPerFace);
    const double ta = exact::tan(std::clamp(fx * step, -HalfSpanRad, HalfSpanRad));
    const double tb = exact::tan(std::clamp(fz * step, -HalfSpanRad, HalfSpanRad));
    Vec3 v{};
    switch (face) {
        case 0: v = { 1.0,  ta,  tb}; break;
        case 1: v = {-1.0, -ta,  tb}; break;
        case 2: v = {-ta,  1.0,  tb}; break;
        case 3: v = { ta, -1.0,  tb}; break;
        case 4: v = { ta,  tb,  1.0}; break;
        default: v = { ta, -tb, -1.0}; break;
    }
    return normalized(v);
}

std::optional<SphereVolumetricArch> archInCubeCell(const SpherePlanet& planet, int face, int64_t cx, int64_t cz) {
    if (planet.time < 400.0 * Myr) return std::nullopt;
    if (cx < -HalfCellsPerFace || cx >= HalfCellsPerFace || cz < -HalfCellsPerFace || cz >= HalfCellsPerFace) {
        return std::nullopt;
    }
    const uint64_t key = (uint64_t(face) << 56) ^ (uint64_t(cx + 0x100000) * 0x9e3779b97f4a7c15ULL)
                       ^ (uint64_t(cz + 0x100000) * 0xbf58476d1ce4e5b9ULL);
    const uint64_t h0 = hash(planet.seed ^ 0x64b19c0dULL, key);
    if (hashUnit(h0) > 0.22) return std::nullopt;

    const double fx = double(cx) + 0.22 + 0.56 * hashUnit(hash(h0, 0x11ULL));
    const double fz = double(cz) + 0.22 + 0.56 * hashUnit(hash(h0, 0x22ULL));
    const Vec3 centerDir = dirFromCubeFace(face, fx, fz);

    const SphereTerrainColumn col = sampleSphereTerrain(planet, centerDir);
    if (col.basement == Basement::Primordial) return std::nullopt;
    if (col.cratonWeight < 0.35) return std::nullopt;
    if (col.oceanConnected && col.ground <= col.seaLevel + 18.0) return std::nullopt;
    if (col.freshwaterLevel > col.ground + 0.25) return std::nullopt;
    // Place arches on realistic sandstone plateaus/benches (<= ~21 deg) so footings always root cleanly.
    if (col.slope < 0.04 || col.slope > 0.38) return std::nullopt;
    if (sphereBedrockAt(planet, col, centerDir) != Material::Sandstone) return std::nullopt;

    const Vec3 ref = std::abs(centerDir.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    const Vec3 e0 = normalized(cross(ref, centerDir));
    const Vec3 n0 = cross(centerDir, e0);
    const double strike = hashUnit(hash(h0, 0x33ULL)) * std::numbers::pi;
    const double cs = exact::cos(strike), sn = exact::sin(strike);

    SphereVolumetricArch arch{};
    arch.centerDir = centerDir;
    arch.axisU = normalized(e0 * cs + n0 * sn);
    arch.axisV = normalized(n0 * cs - e0 * sn);
    arch.baseY = col.ground;
    arch.spanM = 22.0 + 10.0 * hashUnit(hash(h0, 0x44ULL));
    arch.openingWidthM = arch.spanM * 0.56;
    arch.openingHeightM = 9.5 + 5.0 * hashUnit(hash(h0, 0x55ULL));
    arch.bridgeWidthM = 5.0 + 2.6 * hashUnit(hash(h0, 0x66ULL));
    arch.ceilingBottomY = arch.baseY + arch.openingHeightM;
    arch.ceilingTopY = arch.ceilingBottomY + 4.2 + 1.8 * hashUnit(hash(h0, 0x77ULL));
    arch.material = Material::Sandstone;
    return arch;
}

} // namespace

std::vector<SphereVolumetricArch> findSphereArchesNear(const SpherePlanet& planet, Vec3 u, double radiusM) {
    std::vector<SphereVolumetricArch> out;
    if (planet.time < 400.0 * Myr) return out;
    const Vec3 un = normalized(u);
    const CubeCell c = cubeCellOf(un);
    const int64_t reach = std::clamp<int64_t>(int64_t(std::ceil((radiusM + 40.0) / ArchCellM)), 1, 3);
    for (int64_t dz = -reach; dz <= reach; ++dz) {
        for (int64_t dx = -reach; dx <= reach; ++dx) {
            if (auto a = archInCubeCell(planet, c.face, c.cx + dx, c.cz + dz)) {
                const double chordM = length(a->centerDir - un) * PlanetRadius;
                if (chordM <= radiusM + a->spanM * 0.75 + 4.0) {
                    out.push_back(*a);
                }
            }
        }
    }
    return out;
}

std::optional<SphereVolumetricArch> findNearestSphereArch(const SpherePlanet& planet, Vec3 u, double radiusM) {
    if (planet.time < 400.0 * Myr) return std::nullopt;
    const Vec3 un = normalized(u);
    const CubeCell c = cubeCellOf(un);
    const int64_t reach = std::clamp<int64_t>(int64_t(std::ceil((radiusM + 40.0) / ArchCellM)), 1, 2);
    std::optional<SphereVolumetricArch> best;
    double bestDist = 1e30;
    for (int64_t dz = -reach; dz <= reach; ++dz) {
        for (int64_t dx = -reach; dx <= reach; ++dx) {
            if (auto a = archInCubeCell(planet, c.face, c.cx + dx, c.cz + dz)) {
                const double chordM = length(a->centerDir - un) * PlanetRadius;
                if (chordM <= radiusM + a->spanM * 0.75 + 4.0 && chordM < bestDist) {
                    bestDist = chordM;
                    best = *a;
                }
            }
        }
    }
    return best;
}

double archSignedDistance(const SphereVolumetricArch& arch, uint64_t seed, Vec3 u, double altitude) {
    const Vec3 delta = (u - arch.centerDir) * PlanetRadius;
    const double lx = dot(delta, arch.axisU);
    const double lz = dot(delta, arch.axisV);
    const double ly = altitude - arch.baseY;

    const double halfSpan = arch.spanM * 0.5;
    const double halfBridge = arch.bridgeWidthM * 0.5;
    const double topH = arch.ceilingTopY - arch.baseY;
    if (std::abs(lx) > halfSpan + 4.5 || std::abs(lz) > halfBridge + 4.5 || ly < -13.0 || ly > topH + 3.5) {
        return 10.0;
    }

    const double rockNoise = 0.85 * gradientNoise3(seed ^ 0x5a2cULL, lx * 0.16, ly * 0.24, lz * 0.16)
                           + 0.35 * gradientNoise3(seed ^ 0x91e7ULL, lx * 0.45, ly * 0.65, lz * 0.45);

    const double hNorm = std::clamp(ly / std::max(1.0, topH), 0.0, 1.2);
    const double spanAtY = halfSpan * (1.0 - 0.14 * hNorm * hNorm);
    const double widthAtY = halfBridge * (1.08 - 0.28 * hNorm);
    const double lxNorm = lx / std::max(1.0, halfSpan);
    const double domeY = topH * (1.0 - 0.16 * lxNorm * lxNorm);

    // Extend pillars 12 m below baseY so footings root deeply into sloped hillsides with zero floating bases.
    const double dX = std::abs(lx) - spanAtY;
    const double dZ = std::abs(lz) - widthAtY;
    const double dTop = ly - domeY;
    const double dBot = -12.0 - ly;
    const double outer = std::max({dX, dZ, dTop, dBot}) + rockNoise * 0.55;

    const double openHalfW = arch.openingWidthM * 0.5;
    const double openH = arch.openingHeightM;
    const double ex = lx / std::max(1.0, openHalfW);
    const double ey = std::max(0.0, ly) / std::max(1.0, openH);
    const double ellip = exact::hypot(ex, ey) - 1.0;
    const double innerTunnel = -ellip * std::min(openHalfW, openH) - rockNoise * 0.35;

    return std::max(outer, innerTunnel);
}

int archVoxelState(const SphereVolumetricArch& arch, uint64_t seed, Vec3 u, double altitude) {
    const Vec3 delta = (u - arch.centerDir) * PlanetRadius;
    const double lx = dot(delta, arch.axisU);
    const double lz = dot(delta, arch.axisV);
    const double ly = altitude - arch.baseY;
    const double halfSpan = arch.spanM * 0.5;
    const double halfBridge = arch.bridgeWidthM * 0.5;
    const double topH = arch.ceilingTopY - arch.baseY;

    if (std::abs(lx) > halfSpan + 3.5 || std::abs(lz) > halfBridge + 3.5 || ly < -12.5 || ly > topH + 2.5) {
        return 0;
    }
    const double d = archSignedDistance(arch, seed, u, altitude);
    if (d <= 0.0) return +1;

    // Smoothly clear the vaulted window tunnel through the arch fin without carving sharp box shelves outside it.
    const double hNorm = std::clamp(ly / std::max(1.0, topH), 0.0, 1.0);
    const double widthAtY = halfBridge * (1.08 - 0.28 * hNorm);
    const double openHalfW = arch.openingWidthM * 0.5;
    if (ly > 0.25 && ly < arch.openingHeightM && std::abs(lz) <= widthAtY + 0.35 && std::abs(lx) < openHalfW) {
        const double ex = lx / openHalfW;
        const double ey = ly / arch.openingHeightM;
        const double ez = lz / std::max(1.0, widthAtY + 0.35);
        if (ex * ex + ey * ey + 0.18 * ez * ez < 0.90) return -1;
    }
    return 0;
}

double beddingLedgeOffset(uint64_t seed, const SphereTerrainColumn& col, Vec3 u, double altitude) {
    if (col.basement == Basement::Primordial || col.slope <= 0.52 || col.cover >= 0.3) return 0.0;
    if (altitude < col.ground - 36.0 || altitude > col.ground + 2.5) return 0.0;
    const double slopeDrive = smooth01(0.52, 1.15, col.slope);
    const double localWarp = gradientNoise3(seed ^ 0x314159ULL, u.x * 105000.0, u.y * 105000.0, u.z * 105000.0);
    const double phase = (altitude + col.strataWarp) * (2.0 * std::numbers::pi / 9.5) + localWarp * 1.25;
    return exact::sin(phase) * slopeDrive * 1.45;
}

bool isKarstTunnel(uint64_t seed, Vec3 u, double altitude, double depth, double caveFloor) {
    if (depth <= 4.5 || altitude <= caveFloor + 3.0) return false;
    // Isotropic spherical dual-noise intersection: radial altitude scales along unit normal `u` (no equatorial shear).
    constexpr double HorizFreq = PlanetRadius / 34.0;
    constexpr double VertFreq = 1.0 / 18.0;
    const double r1 = HorizFreq + altitude * VertFreq;
    const double r2 = HorizFreq - altitude * VertFreq * 0.92;
    const double n1 = gradientNoise3(seed ^ 0xca7e11ULL, u.x * r1, u.y * r1, u.z * r1);
    const double n2 = gradientNoise3(seed ^ 0xca7e22ULL, u.x * r2 + 17.3, u.y * r2 + 9.1, u.z * r2 + 5.7);
    const double tubeDist = exact::hypot(n1, n2);
    double horizonBoost = 1.0;
    if (caveFloor > -1e4) {
        const double dWater = (altitude - (caveFloor + 22.0)) / 28.0;
        horizonBoost = 1.0 + 0.30 * exact::exp(-dWater * dWater);
    }
    return tubeDist < 0.155 * horizonBoost;
}

} // namespace derivean::sim
