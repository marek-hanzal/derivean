#include "water/fn/CoastalWaves.hpp"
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
constexpr int MaxOceanPathSteps = 24;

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

// Verifies an unobstructed hydraulic air path at or below `passY` connecting `start` out to the open-sea
// perimeter (ground below `baseSea - 0.15 m` or deep open seabed at `±MaxOceanPathSteps`), so sealed dikes
// and interior dry depressions never fill without overtopping (DREV-018).
bool hasOceanPath(const VoxelWorld& world, Cell start, double baseSea, int passY, int minY, int maxY) {
    constexpr int Side = 2 * MaxOceanPathSteps + 1;
    std::array<uint8_t, size_t(Side * Side)> visited{};
    std::vector<std::pair<int, int>> queue;
    queue.reserve(256);
    const auto mark = [&](int dx, int dz) {
        visited[size_t((dz + MaxOceanPathSteps) * Side + (dx + MaxOceanPathSteps))] = 1;
    };
    const auto seen = [&](int dx, int dz) {
        return visited[size_t((dz + MaxOceanPathSteps) * Side + (dx + MaxOceanPathSteps))] != 0;
    };
    mark(0, 0);
    queue.emplace_back(0, 0);
    constexpr std::array<std::pair<int, int>, 4> Dirs{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    for (size_t head = 0; head < queue.size(); ++head) {
        const auto [dx, dz] = queue[head];
        for (const auto [ox, oz] : Dirs) {
            const int nx = dx + ox, nz = dz + oz;
            if (std::abs(nx) > MaxOceanPathSteps || std::abs(nz) > MaxOceanPathSteps) continue;
            if (seen(nx, nz)) continue;
            const int vx = start.x + nx, vz = start.z + nz;
            if (materialAt(world, {vx, passY, vz}) != Material::Air) continue;
            mark(nx, nz);
            const bool atPerimeter = (std::abs(nx) == MaxOceanPathSteps || std::abs(nz) == MaxOceanPathSteps);
            const auto top = coastalTop(world, vx, vz, minY, maxY);
            if (!top) {
                // Deep seabed below minY with open air at maxY: keep walking out to perimeter (interior deep dry
                // pits behind dikes stay enclosed and never trigger open-ocean connectivity; DREV-018).
                if (!known(world, chunkOf({vx, passY, vz})) || materialAt(world, {vx, maxY, vz}) != Material::Air) {
                    continue;
                }
                if (atPerimeter) return true;
                queue.emplace_back(nx, nz);
                continue;
            }
            const double groundY = double(*top + 1) * VoxelSize;
            if (atPerimeter) {
                if (groundY < baseSea - 0.15) return true;
                continue;
            }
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
    uint64_t& cursor) {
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
            const int passY = std::max(airCell.y, int(std::floor(surfaceY / VoxelSize)));
            if (materialAt(world, airCell) == Material::Air && hasOceanPath(world, airCell, baseSea, passY, minY, maxY)) {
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
                if (inBasin) {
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
