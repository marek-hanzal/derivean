// Cohesive coastal swash, ocean-path checks wave-driven spray, and tsunami boundary inflow (about 400 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "terrain/fn/Terrain.hpp"
#include "astronomy/fn/Sky.hpp"
#include "astronomy/fn/Tide.hpp"
#include "weather/constant/Weather.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "terrain/type/TerrainStream.hpp"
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
constexpr int MaxOceanRaySteps = 2 * (LoadRadius + 1) * ChunkSide;
constexpr int MaxOceanBfsRadius = 80;
constexpr size_t MaxOceanBfsVisited = 4096;
constexpr int MaxCoastalPathChecks = 8192;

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

struct OceanBoundary {
    const VoxelWorld& world;
    double sea;
    SolidBoundsXZ solidBounds;
    const planet::Planet* planet;
    const geometry::TangentAnchor* anchor;
    int remaining{MaxCoastalPathChecks};
};

// True only when (vx, passY, vz) has escaped past all enclosing solid walls into the open exterior sea:
// - Streamed worlds: reached outside the loaded horizontal streaming extent (`!loaded && !sky[col]`),
//   evaluated before rejecting unknown voxels and checked against the planet ocean mask.
// - Closed worlds: strictly outside the solid terrain chunk bounding box.
bool isOpenExteriorSea(const OceanBoundary& ocean, int vx, int passY, int vz) {
    const auto& [world, baseSea, solidBounds, planet, anchor, remaining] = ocean;
    if (world.streamed) {
        const Cell ck = chunkOf({vx, passY, vz});
        const bool outsideLoadedExtent =
            !world.streamed->loaded.contains(ck) && !world.streamed->sky.contains({ck.x, 0, ck.z});
        if (!outsideLoadedExtent) return false;
        if (planet && anchor) {
            const geometry::Vec3 u = geometry::normalized(geometry::localToEcef(
                *anchor,
                (double(vx) + 0.5) * double(VoxelSize),
                double(passY) * double(VoxelSize),
                (double(vz) + 0.5) * double(VoxelSize)));
            const terrain::TerrainColumn col = terrain::sampleTerrain(planet::planetTerrainContext(*planet), u);
            return col.oceanConnected && col.ground < baseSea;
        }
        return false;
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
bool hasOceanPath(OceanBoundary& ocean, Cell start, int passY) {
    auto& remaining = ocean.remaining;
    const VoxelWorld& world = ocean.world;
    if (remaining <= 0) return false;
    if (isOpenExteriorSea(ocean, start.x, passY, start.z)) return true;
    if (materialAt(world, {start.x, passY, start.z}) != Material::Air) return false;

    constexpr std::array<std::pair<int, int>, 4> Dirs{{{1, 0}, {-1, 0}, {0, 1}, {0, -1}}};
    const auto reachesSeaByRay = [&](int x, int z) {
        for (const auto [ox, oz] : Dirs) {
            for (int step = 1; step <= MaxOceanRaySteps && remaining > 0; ++step) {
                --remaining;
                const int vx = x + ox * step;
                const int vz = z + oz * step;
                if (isOpenExteriorSea(ocean, vx, passY, vz)) return true;
                if (materialAt(world, {vx, passY, vz}) != Material::Air) break;
            }
        }
        return false;
    };
    if (reachesSeaByRay(start.x, start.z)) return true;

    // Search around nearby corners, with occasional rays to the exterior. Exhausting the budget
    // leaves the connection unknown and does not supply water.
    constexpr int Side = 2 * MaxOceanBfsRadius + 1;
    std::vector<uint8_t> visited(size_t(Side * Side), 0);
    std::vector<std::pair<int, int>> queue;
    queue.reserve(256);
    const auto idxOf = [](int dx, int dz) {
        return size_t((dz + MaxOceanBfsRadius) * Side + (dx + MaxOceanBfsRadius));
    };
    visited[idxOf(0, 0)] = 1;
    queue.emplace_back(0, 0);
    for (size_t head = 0; head < queue.size() && queue.size() < MaxOceanBfsVisited && remaining > 0; ++head) {
        const auto [dx, dz] = queue[head];
        if (head > 0 && (head < 12 || (dx % 16 == 0 && dz % 16 == 0))
            && reachesSeaByRay(start.x + dx, start.z + dz)) return true;
        for (const auto [ox, oz] : Dirs) {
            const int nx = dx + ox, nz = dz + oz;
            if (std::abs(nx) > MaxOceanBfsRadius || std::abs(nz) > MaxOceanBfsRadius) continue;
            const size_t vi = idxOf(nx, nz);
            if (visited[vi]) continue;
            const int vx = start.x + nx, vz = start.z + nz;
            if (isOpenExteriorSea(ocean, vx, passY, vz)) return true;
            visited[vi] = 1;
            if (remaining <= 0) return false;
            --remaining;
            if (materialAt(world, {vx, passY, vz}) != Material::Air) continue;
            queue.emplace_back(nx, nz);
        }
    }
    return false;
}

// An emerged receiver has no local wave. A wet approach column can supply a crest
// head through a clear path at that elevation, while the receiver remains dry otherwise.
double approachingCrest(OceanBoundary& ocean, const water::WaveField& field, const water::WaterFlowGrid* flow,
                        Cell target, int minY, int maxY) {
    const VoxelWorld& world = ocean.world;
    const double baseSea = ocean.sea;
    double surface = baseSea;
    const int submergedY = int(std::ceil(baseSea / VoxelSize)) - 1;
    for (Cell direction : std::array<Cell, 4>{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}}) {
        for (int reach : {1, 4, 8, 16}) {
            const Cell donor = target + direction * reach;
            const auto top = coastalTop(world, donor.x, donor.z, minY, maxY);
            if (!top) continue;
            const double depth = baseSea - double(*top + 1) * VoxelSize;
            if (depth <= 0.0) continue;
            const double x = (double(donor.x) + 0.5) * VoxelSize;
            const double z = (double(donor.z) + 0.5) * VoxelSize;
            const double crest = field.seaLevel + water::sampleWaveField(field, x, z, depth, true, 0.34, flow).height;
            if (crest <= surface) continue;
            const int y = int(std::floor(crest / VoxelSize));
            if (y < target.y) continue;
            bool clear = true;
            for (int step = 0; step < reach && clear; ++step)
                clear = materialAt(world, Cell{target.x, y, target.z} + direction * step) == Material::Air;
            if (clear && hasOceanPath(ocean, donor, submergedY)) surface = crest;
        }
    }
    return surface;
}

} // namespace

void pushWaveImpulse(
    std::vector<water::WaveImpulse>& impulses,
    Position origin,
    double waveTime,
    double energyJoules,
    water::WaveImpulseKind kind) {
    if (impulses.size() >= water::MaxWaveImpulses) impulses.erase(impulses.begin());
    impulses.push_back(water::makeWaveImpulse({origin[0], origin[1], origin[2]}, waveTime, energyJoules, kind));
}

void stepCoastalWaves(
    WaterState& water,
    const VoxelWorld& world,
    const water::WaveField& field,
    Position eye,
    uint64_t& cursor,
    const planet::Planet* planet,
    const geometry::TangentAnchor* anchor,
    const water::WaterFlowGrid* flow) {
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
    // foam stay distributed across 360 degrees with a bounded number of path checks.
    constexpr double GoldenAngle = 2.39996322972865332;
    const bool allowSwash = water.chunks.size() < MaxSwashChunks;
    OceanBoundary ocean{world, baseSea, !world.streamed && allowSwash ? solidChunkBoundsXZ(world) : SolidBoundsXZ{},
                        planet, anchor};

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
        const water::WaveSample sample = water::sampleWaveField(field, wx, wz, bedDepth, true, 0.34, flow);
        const double surfaceY = field.seaLevel + sample.height;

        // Voxel water enters only from a verified ocean path. A crest measured above a
        // wet donor may overtop a receiver above the mean waterline.
        if (allowSwash && ocean.remaining > 0 && groundY >= baseSea - 0.15) {
            const Cell airCell{vx, *top + 1, vz};
            const int held = waterAt(water, airCell);
            if (held < WaterUnits - 16 && materialAt(world, airCell) == Material::Air) {
                bool inBasin = held > 0;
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
                    const bool emerged = groundY >= baseSea;
                    const double swashY = emerged && groundY - baseSea < 1.6
                        && (field.significantHeight > 0.0 || !field.impulses.empty())
                        ? approachingCrest(ocean, field, flow, airCell, minY, maxY) : surfaceY;
                    const double swashDepth = swashY - groundY;
                    if (swashDepth > 0.12 && swashDepth < 1.6) {
                        const int target = std::clamp(int(std::round(swashDepth / VoxelSize * WaterUnits * 0.45)), 24, WaterUnits);
                        const int passY = int(std::floor(swashY / VoxelSize));
                        if (target > held + 16 && (emerged || hasOceanPath(ocean, airCell, passY))) {
                            const int inject = std::min(target - held, WaterUnits / 3);
                            addWater(water, airCell, inject);
                            water.budget.oceanInflow += uint64_t(inject);
                        }
                    }
                }
            }
        }

        // 2. Fine airy sea-spray droplets (2.2..4.4 cm translucent mist, NEVER giant floating blocks!)
        //    spawned strictly on energetic breaking surf crests (sample.breaking > 0.52).
        if (water.foam.size() >= 384) continue;
        if (bedDepth <= 0.0 || surfaceY - groundY <= -0.02 || bedDepth > 1.5 || sample.breaking < 0.52) continue;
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

void stepTsunamiCoast(WaterState& water, const VoxelWorld& world, const planet::World& sphere,
                      const geometry::TangentAnchor& anchor, double calendarSeconds) {
    if (sphere.tsunamis.sources.empty() || !sphere.planet.grid) return;
    const auto& planet = sphere.planet;
    const double meanSea = planet.ocean.seaLevel;
    const double waterHeightAboveDatum = meanSea - weather::weatherDatum((planet).climate);
    astronomy::Instant coastalInstant = sphere.instant;
    coastalInstant.seconds = calendarSeconds;
    const astronomy::Sky sky = calendarSeconds == sphere.instant.seconds ? sphere.sky : astronomy::skyAt(coastalInstant);
    const double tideMean = astronomy::wetTideMean(sky, planet.ocean.tideMoments);
    const auto bounds = world.streamed ? SolidBoundsXZ{} : solidChunkBoundsXZ(world);
    OceanBoundary ocean{world, meanSea, bounds, world.streamed ? &planet : nullptr, &anchor};
    const int low = int(std::floor((meanSea - 8.0) / VoxelSize));
    const int high = int(std::ceil((meanSea + 16.0) / VoxelSize));
    std::vector<Cell> chunks;
    if (world.streamed) {
        for (const auto& [key, sky] : world.streamed->sky) {
            // The streamed horizon below sky is either loaded or unknown solid.
            if (sky * ChunkSide < low) continue;
            chunks.push_back(key);
        }
    } else {
        for (const auto& [key, chunk] : world.chunks) {
            if (key.y * ChunkSide > high || (key.y + 1) * ChunkSide <= low || chunk.occupied == 0) continue;
            chunks.push_back({key.x, 0, key.z});
        }
    }
    std::sort(chunks.begin(), chunks.end(), [](Cell a, Cell b) { return a.x == b.x ? a.z < b.z : a.x < b.x; });
    chunks.erase(std::unique(chunks.begin(), chunks.end()), chunks.end());
    for (size_t i = 0; i < chunks.size() && ocean.remaining > 0; ++i) {
        const Cell key = chunks[(water.ticks + i) % chunks.size()];
        const int baseX = key.x * ChunkSide, baseZ = key.z * ChunkSide;
        const auto dir = geometry::normalized(geometry::localToEcef(anchor, (baseX + ChunkSide / 2) * VoxelSize,
                                                         0.0, (baseZ + ChunkSide / 2) * VoxelSize));
        // Look a chunk either side of the front before taking any voxel samples.
        if (tsunami::tsunamiSignals(sphere.tsunamis, sphere.planet.grid.get(), sphere.planet.ocean,
                                    sphere.planet.topography.elevation, dir, calendarSeconds, 6.0).empty()) continue;
        // The pressure and astronomical tide are evaluated at this coast, never
        // at a player. Hold them constant over a four-metre chunk.
        const double pressureAnomalyPa = sphere.air.pressure.empty() ? 0.0 : water::waterSurfacePressureAnomaly(
            weather::sampleSpectralAir(sphere.air, dir, waterHeightAboveDatum).seaLevelPressure,
            sphere.air.referencePressurePa, waterHeightAboveDatum);
        const double sea = meanSea + water::computeTideEstimate(
            sky, dir * (geometry::PlanetRadius + meanSea), 1.0, pressureAnomalyPa, tideMean).tideHeight;
        ocean.sea = sea;
        const int seaCell = int(std::ceil(sea / VoxelSize)) - 1;
        const int bedMin = seaCell - 4 * VoxelsPerMeter;
        const int crestMax = seaCell + 12 * VoxelsPerMeter;
        // One permutation of the 32x32 columns in each loaded chunk every ~9 s.
        // The range and clock belong to the loaded terrain and water tick.
        for (uint64_t i = 0; i < 4; ++i) {
            const uint64_t sample = ((water.ticks * 4 + i) * 345) % (ChunkSide * ChunkSide);
            const int x = baseX + int(sample % ChunkSide), z = baseZ + int(sample / ChunkSide);
            const auto top = coastalTop(world, x, z, bedMin, crestMax);
            if (!top || *top < seaCell) continue;
            const Cell target{x, *top + 1, z};
            const int held = waterAt(water, target);
            if (held == WaterUnits) continue;
            const double ground = target.y * VoxelSize;
            double head = ground;
            for (const Cell off : std::array<Cell, 4>{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}}) {
                // On a mild slope the inundating head comes from deeper water,
                // not the adjacent cell whose depth-limited wave is already small.
                for (int reach : {1, 2, 4, 8, 16, 32, 64, 128}) {
                    const Cell donor = target + off * reach;
                    const auto bottom = coastalTop(world, donor.x, donor.z, bedMin, crestMax);
                    if (bottom && *bottom >= seaCell) continue;
                    if (!bottom) {
                        // A known open column deeper than the band can still
                        // supply the shore. Use the band depth as a lower-bound proxy.
                        bool open = true;
                        for (int y = bedMin; y <= seaCell && open; ++y)
                            open = materialAt(world, {donor.x, y, donor.z}) == Material::Air;
                        if (!open) continue;
                    }
                    const double h = sea - (bottom ? *bottom + 1 : bedMin) * VoxelSize;
                    const auto u = geometry::normalized(geometry::localToEcef(anchor, (donor.x + 0.5) * VoxelSize,
                                                                    0.0, (donor.z + 0.5) * VoxelSize));
                    const auto wave = tsunami::sampleTsunami(sphere.tsunamis, sphere.planet.grid.get(), sphere.planet.ocean,
                                                             sphere.planet.topography.elevation, u, h, calendarSeconds);
                    const auto flow = geometry::ecefVectorToLocal(anchor, wave.velocity);
                    if (wave.height <= 0.0 || flow.x * off.x + flow.z * off.z >= 0.0) continue;
                    const double surface = sea + wave.height;
                    if (surface <= head) continue;
                    const int crest = int(std::ceil(surface / VoxelSize)) - 1;
                    bool clear = true;
                    for (int step = 0; step <= reach && clear; ++step)
                        for (int y = target.y; y <= crest && clear; ++y)
                            clear = materialAt(world, Cell{x, y, z} + off * step) == Material::Air;
                    if (clear && hasOceanPath(ocean, donor, seaCell)) head = surface;
                }
            }
            // Treat the exterior as a reservoir. Relax the first air cell towards
            // the incident head and hand the admitted finite volume to voxel flow.
            const int fill = int(std::clamp((head - ground) / VoxelSize, 0.0, 1.0) * WaterUnits);
            if (const int added = fill - held; added > 0) {
                addWater(water, target, added);
                water.budget.oceanInflow += uint64_t(added);
            }
        }
    }
}

} // namespace derivean
