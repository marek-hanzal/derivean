#include "water/fn/CoastalWaves.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "water/type/WaterTransfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean {
namespace {

constexpr int ShoreRadiusM = 20;
constexpr int ColumnsPerTick = 96;
constexpr size_t MaxSwashChunks = 48;
constexpr int MaxOceanRaySteps = 320;
constexpr int MaxOceanBfsRadius = 80;
constexpr size_t MaxOceanBfsVisited = 16384;

struct SolidBoundsXZ {
    int minX{1}, maxX{-1}, minZ{1}, maxZ{-1};
    bool valid{};
};

SolidBoundsXZ solidChunkBoundsXZ(const VoxelWorld& world) {
    SolidBoundsXZ b{};
    for (const auto& [key, chunk] : world.chunks) {
        if (chunk.occupied == 0) continue;
        const int x0 = key.x * ChunkSide;
        const int z0 = key.z * ChunkSide;
        const int x1 = x0 + ChunkSide - 1;
        const int z1 = z0 + ChunkSide - 1;
        if (!b.valid) {
            b = {x0, x1, z0, z1, true};
        } else {
            b.minX = std::min(b.minX, x0);
            b.maxX = std::max(b.maxX, x1);
            b.minZ = std::min(b.minZ, z0);
            b.maxZ = std::max(b.maxZ, z1);
        }
    }
    return b;
}

// True only when (vx, passY, vz) has escaped past all enclosing solid walls into the open exterior sea:
// - Streamed worlds: reached outside the loaded horizontal streaming extent (`!loaded && !sky[col]`),
//   evaluated BEFORE rejecting `Unloaded`, and verified against `SpherePlanet::oceanConnected` when supplied
//   (so interior `ck.y >= sky[col]` depressions inside sealed dikes never false-positive, and gentle open
//   beaches reaching the LoadRadius edge never false-negative; DREV-018).
// - Closed worlds: strictly outside the solid terrain chunk bounding box.
bool isOpenExteriorSea(const VoxelWorld& world, int vx, int passY, int vz, double baseSea,
                       const SolidBoundsXZ& solidBounds, const sim::SpherePlanet* planet,
                       const sim::TangentAnchor* anchor) {
    if (world.streamed) {
        const Cell ck = chunkOf({vx, passY, vz});
        const bool outsideLoadedExtent =
            !world.streamed->loaded.contains(ck) && !world.streamed->sky.contains({ck.x, 0, ck.z});
        if (!outsideLoadedExtent) return false;
        if (planet && anchor) {
            const sim::Vec3 u = sim::normalized(sim::localToEcef(
                *anchor,
                (double(vx) + 0.5) * double(VoxelSize),
                double(passY) * double(VoxelSize),
                (double(vz) + 0.5) * double(VoxelSize)));
            const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(*planet, u);
            return col.oceanConnected && col.ground < baseSea;
        }
        return true;
    }
    if (!solidBounds.valid) return true;
    return vx < solidBounds.minX || vx > solidBounds.maxX || vz < solidBounds.minZ || vz > solidBounds.maxZ;
}

double hash01(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return double(x & 0xFFFFFFULL) / double(0x1000000ULL);
}

// Finds the topmost solid terrain voxel in the coastal elevation band [minY .. maxY] at column (vx, vz).
// Returns std::nullopt if the column is unloaded, all air, or solid all the way above maxY.
std::optional<int> coastalTop(const VoxelWorld& world, int vx, int vz, int minY, int maxY) {
    if (!known(world, chunkOf({vx, minY, vz})) && !known(world, chunkOf({vx, maxY, vz}))) return std::nullopt;
    if (materialAt(world, {vx, maxY, vz}) != Material::Air) return std::nullopt;
    for (int y = maxY - 1; y >= minY; --y) {
        if (materialAt(world, {vx, y, vz}) != Material::Air) return y;
    }
    return std::nullopt;
}

// Verifies an unobstructed hydraulic air path at `passY` connecting `start` all the way to the open exterior
// sea (never treating an interior dry depression or arbitrary search perimeter inside a sealed dike as ocean; DREV-018).
bool hasOceanPath(const VoxelWorld& world, Cell start, double baseSea, int passY,
                  const SolidBoundsXZ& solidBounds, const sim::SpherePlanet* planet,
                  const sim::TangentAnchor* anchor) {
    if (isOpenExteriorSea(world, start.x, passY, start.z, baseSea, solidBounds, planet, anchor)) return true;

    // 1. Fast path (~< 1 us on open beaches): cast 4 cardinal rays at `passY` to see if any escapes unobstructed.
    constexpr std::array<std::pair<int, int>, 4> Dirs{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    for (const auto [ox, oz] : Dirs) {
        for (int step = 1; step <= MaxOceanRaySteps; ++step) {
            const int vx = start.x + ox * step;
            const int vz = start.z + oz * step;
            if (isOpenExteriorSea(world, vx, passY, vz, baseSea, solidBounds, planet, anchor)) return true;
            if (materialAt(world, {vx, passY, vz}) != Material::Air) break;
        }
    }

    // 2. Curved-cove fallback: bounded 2D BFS at `passY`. Exhausting the enclosure or budget returns false
    //    (conservative: never invent ocean inflow inside an enclosed dry basin of any size; DREV-018).
    constexpr int Side = 2 * MaxOceanBfsRadius + 1;
    std::vector<uint8_t> visited(size_t(Side * Side), 0);
    std::vector<std::pair<int, int>> queue;
    queue.reserve(256);
    const auto idxOf = [](int dx, int dz) {
        return size_t((dz + MaxOceanBfsRadius) * Side + (dx + MaxOceanBfsRadius));
    };
    visited[idxOf(0, 0)] = 1;
    queue.emplace_back(0, 0);
    for (size_t head = 0; head < queue.size() && queue.size() < MaxOceanBfsVisited; ++head) {
        const auto [dx, dz] = queue[head];
        for (const auto [ox, oz] : Dirs) {
            const int nx = dx + ox, nz = dz + oz;
            if (std::abs(nx) > MaxOceanBfsRadius || std::abs(nz) > MaxOceanBfsRadius) continue;
            const size_t vi = idxOf(nx, nz);
            if (visited[vi]) continue;
            const int vx = start.x + nx, vz = start.z + nz;
            if (isOpenExteriorSea(world, vx, passY, vz, baseSea, solidBounds, planet, anchor)) return true;
            if (materialAt(world, {vx, passY, vz}) != Material::Air) continue;
            visited[vi] = 1;
            queue.emplace_back(nx, nz);
        }
    }
    return false;
}

} // namespace

void pushWaveImpulse(
    std::vector<sim::WaveImpulse>& impulses,
    Position origin,
    double waveTime,
    double energyJoules,
    sim::WaveImpulseKind kind) {
    if (impulses.size() >= sim::MaxWaveImpulses) impulses.erase(impulses.begin());
    impulses.push_back(sim::makeWaveImpulse({origin[0], origin[1], origin[2]}, waveTime, energyJoules, kind));
}

void stepCoastalWaves(
    WaterState& water,
    const VoxelWorld& world,
    const sim::WaveField& field,
    Position eye,
    uint64_t& cursor,
    const sim::SpherePlanet* planet,
    const sim::TangentAnchor* anchor) {
    // Only operate when the world has an ocean and the player is near sea level.
    if (field.seaLevel < -50000.0) return;
    const double baseSea = field.seaLevel + field.tideHeight;
    if (std::abs(eye[1] - baseSea) > 28.0) return;

    const int centerX = int(std::floor(eye[0] / VoxelSize));
    const int centerZ = int(std::floor(eye[2] / VoxelSize));
    const int radiusVoxels = ShoreRadiusM * VoxelsPerMeter;
    const int minY = int(std::floor((baseSea - 2.6) / VoxelSize));
    const int maxY = int(std::floor((baseSea + 4.0) / VoxelSize));

    // Scan a strided golden-angle spiral of voxel columns around the player so shoreline swash & surf
    // foam stay evenly distributed across 360 degrees at < 0.1 ms per tick.
    constexpr double GoldenAngle = 2.39996322972865332;
    const bool allowSwash = water.chunks.size() < MaxSwashChunks;
    const SolidBoundsXZ solidBounds = world.streamed ? SolidBoundsXZ{} : solidChunkBoundsXZ(world);

    for (int i = 0; i < ColumnsPerTick; ++i) {
        const uint64_t idx = cursor++;
        const double rFrac = std::sqrt(hash01(idx * 3ULL + 1ULL));
        const double angle = double(idx) * GoldenAngle;
        const int vx = centerX + int(std::round(std::cos(angle) * rFrac * double(radiusVoxels)));
        const int vz = centerZ + int(std::round(std::sin(angle) * rFrac * double(radiusVoxels)));

        const auto top = coastalTop(world, vx, vz, minY, maxY);
        if (!top) continue;

        const double wx = (double(vx) + 0.5) * VoxelSize;
        const double wz = (double(vz) + 0.5) * VoxelSize;
        const double groundY = double(*top + 1) * VoxelSize;
        const double bedDepth = std::max(0.0, baseSea - groundY);
        const sim::WaveSample sample = sim::sampleWaveField(field, wx, wz, std::max(0.05, bedDepth), true);
        const double surfaceY = field.seaLevel + sample.height;

        // 1. Shoreline voxel swash (hydraulically connected overtopping — never floods sealed dikes/pits; DREV-018):
        const double overrun = surfaceY - groundY;
        const bool energeticOvertop = (sample.height > field.tideHeight + 0.04) || (baseSea > groundY + 0.04);
        if (allowSwash && energeticOvertop && groundY >= baseSea - 0.15 && overrun > 0.12 && overrun < 1.6) {
            const Cell airCell{vx, *top + 1, vz};
            if (materialAt(world, airCell) == Material::Air) {
                bool inBasin = waterAt(water, airCell) > 0;
                if (!inBasin) {
                    int wallCount = 0;
                    for (Cell off : std::array<Cell, 4>{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}}) {
                        const Cell nb = airCell + off;
                        if (materialAt(world, nb) != Material::Air) ++wallCount;
                        else if (waterAt(water, nb) > 0) inBasin = true;
                    }
                    inBasin = inBasin || wallCount >= 2;
                }
                const int passY = std::max(airCell.y, int(std::floor(surfaceY / VoxelSize)));
                if (inBasin && hasOceanPath(world, airCell, baseSea, passY, solidBounds, planet, anchor)) {
                    const int targetUnits = std::clamp(int(std::round((overrun / VoxelSize) * double(WaterUnits) * 0.45)), 24, WaterUnits);
                    const int held = waterAt(water, airCell);
                    if (targetUnits > held + 16) {
                        const int inject = std::min(targetUnits - held, WaterUnits / 3);
                        addWater(water, airCell, inject);
                        water.budget.oceanInflow += uint64_t(inject);
                    }
                }
            }
        }

        // 2. Fine airy sea-spray droplets (2.2..4.4 cm translucent mist, NEVER giant floating blocks!)
        //    spawned strictly on energetic breaking surf crests (sample.breaking > 0.52).
        if (water.foam.size() >= 384) continue;
        if (overrun <= -0.02 || bedDepth > 1.5 || sample.breaking < 0.52) continue;
        if (hash01(idx * 7ULL + 19ULL) > (sample.breaking - 0.45) * 0.35) continue;

        const uint64_t kh = idx * 31ULL + 5ULL;
        const float spraySize = float(0.022 + hash01(kh + 2ULL) * 0.022);
        const double life = 0.28 + hash01(kh + 3ULL) * 0.34;
        const double spawnY = std::max(surfaceY, groundY) + 0.03;
        water.foam.push_back({
            {wx, spawnY, wz},
            {sample.vx * 0.45, 0.55 + hash01(kh + 4ULL) * 0.85, sample.vz * 0.45},
            spraySize,
            life,
            life,
        });
    }
}

} // namespace derivean
