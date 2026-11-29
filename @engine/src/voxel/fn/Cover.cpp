#include "voxel/type/Cover.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

inline double latticeHash(int64_t x, int64_t y, int64_t z) {
    uint64_t h = uint64_t(x) * 0x9e3779b185ebca87ULL
               ^ uint64_t(y) * 0xc2b2ae3d27d4eb4fULL
               ^ uint64_t(z) * 0x165667b19e3779f9ULL;
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return double(h & 0xFFFFFFu) / double(0x1000000u);
}

inline double smooth01(double lo, double hi, double x) {
    const double t = std::clamp((x - lo) / (hi - lo), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

double smoothNoise3(double x, double y, double z) {
    const double fx = std::floor(x), fy = std::floor(y), fz = std::floor(z);
    const int64_t ix = int64_t(fx), iy = int64_t(fy), iz = int64_t(fz);
    double tx = x - fx, ty = y - fy, tz = z - fz;
    tx = tx * tx * (3.0 - 2.0 * tx);
    ty = ty * ty * (3.0 - 2.0 * ty);
    tz = tz * tz * (3.0 - 2.0 * tz);

    const auto mix = [](double a, double b, double t) { return a + (b - a) * t; };
    const double c000 = latticeHash(ix,     iy,     iz);
    const double c100 = latticeHash(ix + 1, iy,     iz);
    const double c010 = latticeHash(ix,     iy + 1, iz);
    const double c110 = latticeHash(ix + 1, iy + 1, iz);
    const double c001 = latticeHash(ix,     iy,     iz + 1);
    const double c101 = latticeHash(ix + 1, iy,     iz + 1);
    const double c011 = latticeHash(ix,     iy + 1, iz + 1);
    const double c111 = latticeHash(ix + 1, iy + 1, iz + 1);
    const double z0 = mix(mix(c000, c100, tx), mix(c010, c110, tx), ty);
    const double z1 = mix(mix(c001, c101, tx), mix(c011, c111, tx), ty);
    return mix(z0, z1, tz);
}

} // namespace

SurfaceCover coverAt(const TerrainCover& cover, Cell surface) {
    const Cell key = chunkOf(surface);
    const auto chunk = cover.find(key);
    return chunk == cover.end() ? SurfaceCover{} : coverAt(chunk->second, surface - key * ChunkSide);
}

void setCover(TerrainCover& cover, Cell surface, SurfaceCover deposit) {
    const Cell key = chunkOf(surface);
    const uint16_t index = coverIndex(surface - key * ChunkSide);
    if (deposit.steps) {
        cover[key].insert_or_assign(index, deposit);
    } else if (const auto chunk = cover.find(key); chunk != cover.end()) {
        chunk->second.erase(index);
        if (chunk->second.empty()) cover.erase(chunk);
    }
}

uint8_t thermalAt(const TerrainThermal& thermal, Cell cell) {
    const Cell key = chunkOf(cell);
    const auto chunk = thermal.find(key);
    return chunk == thermal.end() ? 0 : thermalAt(chunk->second, cell - key * ChunkSide);
}

void setThermal(TerrainThermal& thermal, Cell cell, uint8_t code) {
    const Cell key = chunkOf(cell);
    const uint16_t index = coverIndex(cell - key * ChunkSide);
    if (code) {
        thermal[key].insert_or_assign(index, code);
    } else if (const auto chunk = thermal.find(key); chunk != thermal.end()) {
        chunk->second.erase(index);
        if (chunk->second.empty()) thermal.erase(chunk);
    }
}

double convectiveLavaKelvin(double wx, double wy, double wz, double bulkK, double solidusK,
                            double cellEdgeM, int exposedAirFaces, double exposure) {
    const double edge = std::max(cellEdgeM, 0.125);
    const double medFade = 1.0 - smooth01(6.0, 28.0, edge);
    const double fineFade = 1.0 - smooth01(0.75, 4.5, edge);

    // Broad convective mantle plates (~75 m) + domain warp so chilled dark crust islands
    // separate sweeping incandescent upwelling rivers identically across near & far LODs.
    const double w = smoothNoise3(wx * 0.020 + 17.3, wy * 0.014, wz * 0.020 - 9.1);
    const double n0 = smoothNoise3(wx * 0.013 + (w - 0.5) * 1.1, wy * 0.010, wz * 0.013 - (w - 0.5) * 1.1);
    const double n1 = medFade > 0.01
        ? smoothNoise3(wx * 0.056 + w * 2.0, wy * 0.036, wz * 0.056 - w * 1.8)
        : 0.5;
    const double r1 = 1.0 - std::abs(n1 * 2.0 - 1.0);
    const double crack1 = std::pow(std::clamp(r1, 0.0, 1.0), 3.6) * smooth01(0.24, 0.72, n0) * medFade;

    double crack2 = 0.0;
    if (fineFade > 0.01) {
        const double n2 = smoothNoise3(wx * 0.24 - w * 1.5, wy * 0.16, wz * 0.24 + w * 1.3);
        const double r2 = 1.0 - std::abs(n2 * 2.0 - 1.0);
        crack2 = std::pow(std::clamp(r2, 0.0, 1.0), 4.2) * smooth01(0.28, 0.76, n1) * fineFade;
    }

    const double poolDriver = n0 * 0.62 + n1 * 0.38;
    const double pool = smooth01(0.55, 0.85, poolDriver);
    // Gentle shoreline taper only right along crust plate edges (exposure in [0.50, 0.62]) keeps
    // vibrant golden rivers across the open magma ocean while preventing razor-sharp cliffs at crust edges.
    const double shoreOpen = smooth01(0.46, 0.64, exposure);
    const double aperture = std::clamp(std::max(pool * 0.94, std::max(crack1, crack2 * 0.78)) * (0.48 + 0.52 * shoreOpen), 0.0, 1.0);

    // Calibrated radiative skin temperature: ~60% dark obsidian crust (560-760 K), crimson fractured
    // rims (820-1160 K), molten orange rivers (1180-1400 K), rare golden cores (1440-1550 K).
    const double bulkHeat = smooth01(920.0, 1780.0, bulkK);
    const double crustK = 560.0 + 165.0 * n1 * bulkHeat;
    const double peakK = std::clamp(std::max(bulkK - 210.0, solidusK + 180.0), 1160.0, 1550.0);
    const double exposureDrop = double(std::max(0, exposedAirFaces - 1)) * 55.0;

    // Subtle quantized per-cell shade step so adjacent voxels show crisp individual thermal tones.
    const double cellStep = (latticeHash(int64_t(std::floor(wx / edge)), int64_t(std::floor(wy / edge)),
                                         int64_t(std::floor(wz / edge))) - 0.5)
                          * 62.0 * (1.0 - smooth01(1.0, 12.0, edge));
    const double skinK = crustK + (peakK - crustK) * std::pow(aperture, 1.25) - exposureDrop + cellStep;
    return std::clamp(skinK, 520.0, 1580.0);
}

double thinCrustOverLavaKelvin(double wx, double wy, double wz, double bulkK, double solidusK,
                               double cellEdgeM, int exposedAirFaces, double exposure) {
    // Solid floating Hadean crust over active magma always stays in the dark volcanic crust thermal
    // regime (>= 545 K) threaded by conducted crimson fractures (up to 1080 K near open magma edges)
    // so contour risers never flash unheated olive-green and crust never looks like a flat black cutout.
    const double meltK = convectiveLavaKelvin(wx, wy, wz, bulkK, solidusK, cellEdgeM, exposedAirFaces, 0.54);
    const double edgeWarmth = 0.25 + 0.75 * smooth01(0.05, 0.50, exposure);
    const double t = std::clamp((meltK - 520.0) / 860.0, 0.0, 1.0);
    return std::clamp(545.0 + edgeWarmth * (55.0 + std::pow(t, 1.35) * 480.0), 545.0, 1080.0);
}

} // namespace derivean
