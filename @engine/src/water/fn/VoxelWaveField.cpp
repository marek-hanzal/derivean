// Cohesive nested 2-ring (40x40 m @ 25 cm + 200x200 m @ 1.25 m) threaded 2.5D conservative
// shallow-water equations (Saint-Venant 1871; Audusse et al. 2004 hydrostatic reconstruction;
// Kurganov & Petrova 2007), 3D overhanging breaking "surfer" wave barrels (McCowan 1894),
// synchronized 1/16 foam spray cubes, river-to-sea currents, 80 kg player & debris wakes,
// material-conserving Shields (1936) 1/16 erosion/deposition, and optics-decoupled greedy meshing (1121 lines).
#include "water/type/VoxelWaveField.hpp"
#include "game/type/Game.hpp"
#include "game/type/WorldProjection.hpp"
#include "physics/constant/Gravity.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "voxel/type/CellCache.hpp"
#include "water/fn/Waves.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>

namespace derivean {
namespace {

constexpr int N = VoxelWaveGridSide;
constexpr int SpongeCells = 3;
constexpr int32_t QuantUnset = -2000000000;
constexpr double VirtualFloorDepth = 2.0;       // Airy rest-layer depth over deep ocean/lakes (leaves +2.5 m crest headroom)
constexpr double MaxFluxDepth = 4.5;            // CFL depth ceiling: (5.5 + sqrt(9.81*4.5)) * (1/150) / 0.25 = 0.324 < 0.45
constexpr double MaxFlowSpeed = 5.5;            // m/s CFL-safe velocity clamp
constexpr double DryEps = 0.004;                // m minimum active film depth (~half a 1/16 step)
constexpr float VoxelToWaveArea = float((double(VoxelSize) * double(VoxelSize)) / (VoxelWaveCellEdge * VoxelWaveCellEdge)); // exact 0.25
constexpr size_t MaxBarrels = 256;
constexpr uint8_t FlagValid = 1u;
constexpr uint8_t FlagOcean = 2u;
constexpr uint8_t FlagSaline = 4u;
constexpr uint8_t FlagDeepFloor = 8u;           // bedY clamped to static virtual Airy floor (meanSurfaceY - VirtualFloorDepth)

template <typename Fn>
void runParallel(core::Workers* crew, int count, int grain, Fn&& fn) {
    if (crew && count > grain) {
        crew->parallelFor(count, std::forward<Fn>(fn), grain);
    } else if (count > 0) {
        fn(0, count);
    }
}

inline size_t idxOf(int i, int j) { return size_t(j) * size_t(N) + size_t(i); }

inline double cellWorldX(const VoxelWaveState& st, int i) {
    return (double(st.originX + i) + 0.5) * st.cellEdge;
}
inline double cellWorldZ(const VoxelWaveState& st, int j) {
    return (double(st.originZ + j) + 0.5) * st.cellEdge;
}

inline int bucketIndex(uint8_t flags) {
    if (flags & FlagOcean) return 0;
    return (flags & FlagSaline) ? 2 : 1;
}

inline void dirtyCoverChunkAndBorders(Game& game, std::unordered_set<Cell, CellHash>& dirtyCover, Cell bedCell) {
    const Cell ck = chunkOf(bedCell);
    dirtyCover.insert(ck);
    game.dirtyColliders.insert(ck);
    const Cell local = bedCell - ck * ChunkSide;
    for (const Cell d : std::array<Cell, 4>{{{-1, 0, 0}, {1, 0, 0}, {0, 0, -1}, {0, 0, 1}}}) {
        if ((d.x < 0 && local.x == 0) || (d.x > 0 && local.x == ChunkSide - 1) ||
            (d.z < 0 && local.z == 0) || (d.z > 0 && local.z == ChunkSide - 1)) {
            dirtyCover.insert(ck + d);
        }
    }
}

// Thread-safe const voxel lookup using a worker-local CellCache (never mutates VoxelWorld::found).
Material localMaterialAt(CellCache<const TerrainChunk>& cache, const VoxelWorld& world, Cell point) {
    const Cell key = chunkOf(point);
    const TerrainChunk* chunk = cachedFindConst(cache, world.chunks, key);
    if (!chunk) return Material::Air;
    const Cell local = point - key * ChunkSide;
    const int tx = local.x / VoxelsPerMeter, ty = local.y / VoxelsPerMeter, tz = local.z / VoxelsPerMeter;
    const int ox = local.x - tx * VoxelsPerMeter, oy = local.y - ty * VoxelsPerMeter, oz = local.z - tz * VoxelsPerMeter;
    constexpr int kTileSide = TerrainChunk::TileSide;
    const size_t tileIdx = size_t((ty * kTileSide + tz) * kTileSide + tx);
    const size_t offset = size_t((oy * VoxelsPerMeter + oz) * VoxelsPerMeter + ox);
    const TerrainTile& tile = chunk->tiles[tileIdx];
    return tile.detail ? (*tile.detail)[offset] : tile.uniform;
}

// Samples one 0.125 m sub-voxel column upward from below `fallbackGround` so bridges, piers, and
// overhanging cliffs with >= 0.5 m clearance above the bed are ignored while ground-anchored dikes are kept.
double sampleSubVoxelBed(const Game& game, CellCache<const TerrainChunk>& chunkCache,
                         int vx, int vz, int baseVy, double fallbackGround) {
    if (!known(game.world, chunkOf({vx, baseVy, vz}))) return fallbackGround;
    const int loY = baseVy - 12;
    const int hiY = baseVy + 12;
    bool seenSolid = false;
    double topSolid = double(loY) * double(VoxelSize);
    int airRun = 0;
    for (int y = loY; y <= hiY; ++y) {
        const Cell c{vx, y, vz};
        if (!known(game.world, chunkOf(c))) {
            if (seenSolid) break;
            continue;
        }
        const Material m = localMaterialAt(chunkCache, game.world, c);
        if (m != Material::Air && m != Material::Water) {
            const SurfaceCover cov = coverAt(game.world.cover, c);
            topSolid = double(y + 1) * double(VoxelSize) + double(cov.steps) * CoverStepHeight;
            seenSolid = true;
            airRun = 0;
        } else if (seenSolid) {
            // Stop once open air rises >= 0.5 m (4 voxels) above the continuous ground surface.
            if (++airRun >= 4) break;
        }
    }
    return seenSolid ? topSolid : double(loY) * double(VoxelSize);
}

// Samples all 2x2 sub-voxels covered by a 0.25 m wave cell `(wx, wz)` so 1-voxel-wide player dikes
// and 1-voxel-wide dug canals both couple immediately to the 1/16 wave field.
double sampleBedElevation(const Game& game, CellCache<const TerrainChunk>& chunkCache,
                          double wx, double wz, double fallbackGround) {
    const int baseVx = int(std::floor((wx - 0.5 * VoxelWaveCellEdge) / double(VoxelSize) + 1e-6));
    const int baseVz = int(std::floor((wz - 0.5 * VoxelWaveCellEdge) / double(VoxelSize) + 1e-6));
    const int baseVy = int(std::floor(fallbackGround / double(VoxelSize)));
    if (!known(game.world, chunkOf({baseVx, baseVy, baseVz}))) return fallbackGround;

    double hi = -1e30, lo = 1e30, sum = 0.0;
    for (int dz = 0; dz < 2; ++dz) {
        for (int dx = 0; dx < 2; ++dx) {
            const double h = sampleSubVoxelBed(game, chunkCache, baseVx + dx, baseVz + dz, baseVy, fallbackGround);
            hi = std::max(hi, h);
            lo = std::min(lo, h);
            sum += h;
        }
    }
    if (hi > fallbackGround + 0.08) return hi; // 1-voxel-wide dike/wall blocks water cleanly
    if (lo < fallbackGround - 0.08) return lo; // 1-voxel-wide dug canal drains water cleanly
    return sum * 0.25;
}

struct BoundaryForcing {
    double bedY{};
    double meanSurfaceY{-1e6};
    double surfaceY{-1e6};
    double velX{};
    double velZ{};
    bool openOcean{};
    bool saline{};
    bool wet{};
};

BoundaryForcing sampleBoundaryForcing(const Game& game, const planet::PlanetSummary& pMeta,
                                      CellCache<const TerrainChunk>& chunkCache,
                                      double wx, double wz, double calendarSeconds, planet::QueryHint& hint,
                                      bool sampleSubVoxels) {
    BoundaryForcing out{};
    const auto& sphere = game.nature.sphere;
    const geometry::Vec3 dir = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * wx + game.anchor.south * wz);
    const terrain::TerrainColumn col = planet::samplePlanetTerrain(sphere, dir, &hint);
    const bool hasOcean = pMeta.hasOcean;
    // Skip expensive 2x2x25 voxel bed walks on the coarse 1.25 m outer ring or in deep open ocean.
    out.bedY = (!sampleSubVoxels || (hasOcean && col.oceanConnected && col.ground < pMeta.seaLevel - 10.0))
        ? col.ground
        : sampleBedElevation(game, chunkCache, wx, wz, col.ground);

    if (hasOcean && col.oceanConnected) {
        const double meanSea = pMeta.seaLevel + game.waves.tideHeight;
        const double bedDepth = std::max(0.0, meanSea - out.bedY);
        // Match Water.vert.slang (foot = 0.0) so outer voxel-wave boundary matches level 1+ WaterSheet elevation.
        const water::WaveSample ws = water::sampleWaveField(game.waves, wx, wz, bedDepth, true, 0.0, &game.waterFlow);
        const auto tsunami = planet::sampleWorldTsunami(sphere, dir, bedDepth, calendarSeconds);
        const double eta = pMeta.seaLevel + ws.height + tsunami.height;
        if (eta > out.bedY + DryEps) {
            out.meanSurfaceY = meanSea;
            out.surfaceY = eta;
            out.openOcean = true;
            out.saline = true;
            out.wet = true;
            const water::WaterFlowSample flow = water::sampleWaterFlow(game.waterFlow, wx, wz, water::WaterMedium::Marine);
            const geometry::Vec3 tsVel = geometry::ecefVectorToLocal(game.anchor, tsunami.velocity);
            // Linear shallow-layer orbital surge velocity u = (c / h_eff) * eta_wave using the static Airy layer depth.
            const double effDepth = std::clamp(bedDepth, 0.35, VirtualFloorDepth);
            const double celerity = std::sqrt(double(Gravity) * effDepth);
            const double waveAnomaly = ws.height - game.waves.tideHeight;
            const double orbScale = std::clamp(waveAnomaly / effDepth, -0.60, 0.60);
            double waveDirX = 0.0, waveDirZ = 0.0;
            for (const auto& c : game.waves.components) {
                waveDirX += c.dirX * c.amplitude;
                waveDirZ += c.dirZ * c.amplitude;
            }
            const double wLen = std::hypot(waveDirX, waveDirZ);
            if (wLen > 1e-4) {
                out.velX += (waveDirX / wLen) * celerity * orbScale * 0.78;
                out.velZ += (waveDirZ / wLen) * celerity * orbScale * 0.78;
            }
            if (flow.valid) {
                out.velX += flow.velX;
                out.velZ += flow.velZ;
            }
            out.velX += tsVel.x;
            out.velZ += tsVel.z;
        }
    }

    // River / inland lake forcing (plus river-to-sea mouth jet discharge into coastal water!).
    if (col.freshwaterLevel > out.bedY + DryEps) {
        const water::WaterFlowSample fresh = water::sampleWaterFlow(game.waterFlow, wx, wz, water::WaterMedium::Fresh);
        if (!out.wet || col.freshwaterLevel > out.surfaceY) {
            out.meanSurfaceY = col.freshwaterLevel;
            out.surfaceY = col.freshwaterLevel;
            out.openOcean = false;
            out.saline = col.marinePool;
            out.wet = true;
            if (fresh.valid) {
                out.velX = fresh.velX;
                out.velZ = fresh.velZ;
            }
        } else if (fresh.valid) {
            // River mouth pouring directly into sea: inject outward river momentum into the coastal zone!
            out.velX += fresh.velX * 0.75;
            out.velZ += fresh.velZ * 0.75;
        }
    }
    if (col.riverLevel != ocean::DryWaterLevel && col.riverLevel > out.bedY + DryEps) {
        const geometry::Vec3 riverVel = geometry::ecefVectorToLocal(game.anchor, col.riverVelocity);
        if (!out.wet || col.riverLevel >= out.surfaceY) {
            out.meanSurfaceY = col.riverLevel;
            out.surfaceY = col.riverLevel;
            out.openOcean = false;
            out.saline = false;
            out.wet = true;
            out.velX = riverVel.x;
            out.velZ = riverVel.z;
        } else {
            out.velX += riverVel.x * 0.75;
            out.velZ += riverVel.z * 0.75;
        }
    }
    return out;
}

// Shields (1936) critical flow speed (m/s) for mobilizing 1/16 loose bed layers in shallow flow.
double shieldsCriticalSpeedMs(Material m) {
    switch (m) {
        case Material::Snow:
        case Material::VolcanicAsh: return 0.55;
        case Material::Silt:        return 0.70;
        case Material::Sand:        return 0.95;
        case Material::Soil:
        case Material::Clay:        return 1.35;
        case Material::Gravel:      return 2.10;
        default:                    return 1e9;
    }
}

void initCellFromForcing(VoxelWaveCell& c, const BoundaryForcing& f) {
    const bool deepFloor = f.wet && (f.bedY < f.meanSurfaceY - VirtualFloorDepth);
    const double effBedY = deepFloor ? (f.meanSurfaceY - VirtualFloorDepth) : f.bedY;
    c.bedY = float(effBedY);
    c.flags = FlagValid | (f.openOcean ? FlagOcean : 0) | (f.saline ? FlagSaline : 0)
            | (deepFloor ? FlagDeepFloor : 0);
    if (f.wet) {
        const double depth = std::clamp(f.surfaceY - effBedY, 0.0, MaxFluxDepth);
        c.h = float(depth);
        c.hu = float(depth * std::clamp(f.velX, -MaxFlowSpeed, MaxFlowSpeed));
        c.hv = float(depth * std::clamp(f.velZ, -MaxFlowSpeed, MaxFlowSpeed));
    }
}

// Bilinearly couples an inner SWE ring's wet open-water sponge cell to a surrounding coarser SWE ring
// so refracted coastal swells propagate seamlessly across the 20 m boundary into the 1/16 surf zone.
bool sampleOuterRingForcing(const VoxelWaveState& outer, double wx, double wz, BoundaryForcing& out) {
    if (!outer.initialized || !outer.hasWater || outer.cells.size() != size_t(N * N)) return false;
    const double gx = wx / outer.cellEdge - double(outer.originX) - 0.5;
    const double gz = wz / outer.cellEdge - double(outer.originZ) - 0.5;
    const int i0 = int(std::floor(gx));
    const int j0 = int(std::floor(gz));
    if (i0 < SpongeCells || i0 >= N - SpongeCells - 1 || j0 < SpongeCells || j0 >= N - SpongeCells - 1) return false;
    const VoxelWaveCell& c00 = outer.cells[idxOf(i0, j0)];
    const VoxelWaveCell& c10 = outer.cells[idxOf(i0 + 1, j0)];
    const VoxelWaveCell& c01 = outer.cells[idxOf(i0, j0 + 1)];
    const VoxelWaveCell& c11 = outer.cells[idxOf(i0 + 1, j0 + 1)];
    // Only override open-water cells where all 4 surrounding outer cells are wet AND match the same
    // water domain (ocean vs freshwater), preventing coastal lagoons or elevated ponds from blending with sea level.
    const auto matchesOuter = [&](const VoxelWaveCell& c) {
        return c.h > float(DryEps) && (bool(c.flags & FlagOcean) == out.openOcean);
    };
    if (!matchesOuter(c00) || !matchesOuter(c10) || !matchesOuter(c01) || !matchesOuter(c11)) return false;
    const double fx = std::clamp(gx - double(i0), 0.0, 1.0);
    const double fz = std::clamp(gz - double(j0), 0.0, 1.0);
    const auto bilerp = [&](double a, double b, double c, double d) {
        return (a * (1.0 - fx) + b * fx) * (1.0 - fz) + (c * (1.0 - fx) + d * fx) * fz;
    };
    const auto velX = [](const VoxelWaveCell& c) { return double(c.hu) / double(c.h); };
    const auto velZ = [](const VoxelWaveCell& c) { return double(c.hv) / double(c.h); };
    out.surfaceY = bilerp(double(c00.bedY) + double(c00.h), double(c10.bedY) + double(c10.h),
                          double(c01.bedY) + double(c01.h), double(c11.bedY) + double(c11.h));
    out.velX = bilerp(velX(c00), velX(c10), velX(c01), velX(c11));
    out.velZ = bilerp(velZ(c00), velZ(c10), velZ(c01), velZ(c11));
    out.wet = out.surfaceY > out.bedY + DryEps;
    return out.wet;
}

void scrollOrInitGrid(Game& game, VoxelWaveState& st, double calendarSeconds) {
    const Position feet = game.physics.feet();
    const int targetOriginX = int(std::floor(feet[0] / st.cellEdge)) - N / 2;
    const int targetOriginZ = int(std::floor(feet[2] / st.cellEdge)) - N / 2;
    const bool sampleSubVoxels = st.enableBarrelsAndErosion;
    core::Workers* crew = game.nature.crew ? &*game.nature.crew : nullptr;

    if (!st.initialized || st.cells.size() != size_t(N * N)) {
        const planet::PlanetSummary pMeta = planet::planetMeta(game.nature.sphere.planet);
        st.cells.assign(size_t(N * N), VoxelWaveCell{});
        st.scratch.assign(size_t(N * N), VoxelWaveCell{});
        st.quantCache.assign(size_t(N * N), QuantUnset);
        st.quantScratch.assign(size_t(N * N), QuantUnset);
        st.barrels.clear();
        st.originX = targetOriginX;
        st.originZ = targetOriginZ;
        st.baseY = int(std::floor(feet[1] / VoxelWaveYEdge));
        std::atomic<bool> anyWet{false};
        runParallel(crew, N, 8, [&](int jBegin, int jEnd) {
            planet::QueryHint hint{};
            CellCache<const TerrainChunk> chunkCache;
            bool localWet = false;
            for (int j = jBegin; j < jEnd; ++j) {
                const double wz = cellWorldZ(st, j);
                for (int i = 0; i < N; ++i) {
                    const double wx = cellWorldX(st, i);
                    const BoundaryForcing f = sampleBoundaryForcing(game, pMeta, chunkCache, wx, wz, calendarSeconds, hint, sampleSubVoxels);
                    VoxelWaveCell& c = st.cells[idxOf(i, j)];
                    initCellFromForcing(c, f);
                    if (f.wet) localWet = true;
                }
            }
            if (localWet) anyWet.store(true, std::memory_order_relaxed);
        });
        st.hasWater = anyWet.load(std::memory_order_relaxed);
        st.initialized = true;
        return;
    }

    // Scroll rolling window when player moves >= 8 cells off center (2 m inner, 10 m outer).
    const int dx = targetOriginX - st.originX;
    const int dz = targetOriginZ - st.originZ;
    if (std::abs(dx) < 8 && std::abs(dz) < 8) return;

    const planet::PlanetSummary pMeta = planet::planetMeta(game.nature.sphere.planet);
    std::fill(st.scratch.begin(), st.scratch.end(), VoxelWaveCell{});
    if (st.quantCache.size() != size_t(N * N)) st.quantCache.assign(size_t(N * N), QuantUnset);
    st.quantScratch.assign(size_t(N * N), QuantUnset);
    st.originX = targetOriginX;
    st.originZ = targetOriginZ;
    st.baseY = int(std::floor(feet[1] / VoxelWaveYEdge));
    runParallel(crew, N, 8, [&](int jBegin, int jEnd) {
        planet::QueryHint hint{};
        CellCache<const TerrainChunk> chunkCache;
        for (int j = jBegin; j < jEnd; ++j) {
            const int oldJ = j + dz;
            const double wz = cellWorldZ(st, j);
            for (int i = 0; i < N; ++i) {
                const int oldI = i + dx;
                if (oldI >= 0 && oldI < N && oldJ >= 0 && oldJ < N) {
                    const size_t oldK = idxOf(oldI, oldJ);
                    st.scratch[idxOf(i, j)] = st.cells[oldK];
                    st.quantScratch[idxOf(i, j)] = st.quantCache[oldK];
                } else {
                    const double wx = cellWorldX(st, i);
                    const BoundaryForcing f = sampleBoundaryForcing(game, pMeta, chunkCache, wx, wz, calendarSeconds, hint, sampleSubVoxels);
                    initCellFromForcing(st.scratch[idxOf(i, j)], f);
                }
            }
        }
    });
    st.cells.swap(st.scratch);
    st.quantCache.swap(st.quantScratch);
}

// Single conservative 2.5D shallow-water substep with Audusse et al. (2004) well-balanced hydrostatic
// reconstruction, Kurganov & Petrova (2007) Rusanov fluxes, wetting/drying, and Manning drag.
void stepShallowWaterSubstep(VoxelWaveState& st, float subDt, core::Workers* crew,
                             std::vector<VoxelWaveBarrel>& outSplashdowns) {
    const float g = float(Gravity);
    const float invDx = float(1.0 / st.cellEdge);
    const float halfDtInvDx = 0.5f * subDt * invDx;
    auto& src = st.cells;
    auto& dst = st.scratch;

    struct PendingBarrel {
        VoxelWaveBarrel barrel;
        size_t cellIdx{};
        float u{}, v{};
    };
    constexpr int kStrips = 16;
    std::array<std::vector<PendingBarrel>, kStrips> stripBarrels;
    const int totalRows = N - 2;
    const bool canSpawnBarrels = st.enableBarrelsAndErosion && st.barrels.size() < MaxBarrels;

    runParallel(crew, kStrips, 1, [&](int sBegin, int sEnd) {
        for (int strip = sBegin; strip < sEnd; ++strip) {
            const int jBegin = 1 + (strip * totalRows) / kStrips;
            const int jEnd = 1 + ((strip + 1) * totalRows) / kStrips;
            auto& localBarrels = stripBarrels[size_t(strip)];
            for (int j = jBegin; j < jEnd; ++j) {
                for (int i = 1; i < N - 1; ++i) {
                    const size_t k = idxOf(i, j);
                    const VoxelWaveCell& c = src[k];
                    const VoxelWaveCell& xm = src[k - 1];
                    const VoxelWaveCell& xp = src[k + 1];
                    const VoxelWaveCell& zm = src[k - size_t(N)];
                    const VoxelWaveCell& zp = src[k + size_t(N)];

                    // Early-out dry interior cells surrounded by dry neighbors.
                    if (c.h <= 0.0f && xm.h <= 0.0f && xp.h <= 0.0f && zm.h <= 0.0f && zp.h <= 0.0f) {
                        dst[k] = c;
                        continue;
                    }

                    const auto velOf = [](const VoxelWaveCell& cell) -> std::pair<float, float> {
                        if (cell.h <= float(DryEps)) return {0.0f, 0.0f};
                        const float invH = 1.0f / cell.h;
                        return {std::clamp(cell.hu * invH, -float(MaxFlowSpeed), float(MaxFlowSpeed)),
                                std::clamp(cell.hv * invH, -float(MaxFlowSpeed), float(MaxFlowSpeed))};
                    };

                    const auto [uC, vC] = velOf(c);
                    const auto [uXm, vXm] = velOf(xm);
                    const auto [uXp, vXp] = velOf(xp);
                    const auto [uZm, vZm] = velOf(zm);
                    const auto [uZp, vZp] = velOf(zp);

                    // Well-balanced hydrostatic surface elevations η = bedY + h for breaking-slope diagnostics.
                    const float etaC = c.bedY + c.h;
                    const auto wallEta = [&](const VoxelWaveCell& nb) {
                        return nb.h > float(DryEps) ? (nb.bedY + nb.h) : std::max(nb.bedY, etaC);
                    };
                    const float etaXm = (c.h > float(DryEps)) ? wallEta(xm) : (xm.h > float(DryEps) ? xm.bedY + xm.h : c.bedY);
                    const float etaXp = (c.h > float(DryEps)) ? wallEta(xp) : (xp.h > float(DryEps) ? xp.bedY + xp.h : c.bedY);
                    const float etaZm = (c.h > float(DryEps)) ? wallEta(zm) : (zm.h > float(DryEps) ? zm.bedY + zm.h : c.bedY);
                    const float etaZp = (c.h > float(DryEps)) ? wallEta(zp) : (zp.h > float(DryEps) ? zp.bedY + zp.h : c.bedY);

                    // Audusse et al. (2004) hydrostatic reconstruction + Rusanov intercell fluxes.
                    const auto flux1D = [&](float hL, float uL, float vL, float bL,
                                            float hR, float uR, float vR, float bR,
                                            float& hLsOut, float& hRsOut,
                                            float& fH, float& fHu, float& fHv) {
                        const float zStar = std::max(bL, bR);
                        const float hLs = std::min(std::max(0.0f, bL + hL - zStar), float(MaxFluxDepth));
                        const float hRs = std::min(std::max(0.0f, bR + hR - zStar), float(MaxFluxDepth));
                        hLsOut = hLs;
                        hRsOut = hRs;
                        if (hLs <= 0.0f && hRs <= 0.0f) { fH = fHu = fHv = 0.0f; return; }
                        const float aMax = std::max(std::abs(uL) + std::sqrt(g * hLs), std::abs(uR) + std::sqrt(g * hRs));
                        const float qL = hLs * uL, qR = hRs * uR;
                        fH = 0.5f * (qL + qR) - 0.5f * aMax * (hRs - hLs);
                        fHu = 0.5f * (qL * uL + 0.5f * g * hLs * hLs + qR * uR + 0.5f * g * hRs * hRs) - 0.5f * aMax * (qR - qL);
                        fHv = 0.5f * (qL * vL + qR * vR) - 0.5f * aMax * (hRs * vR - hLs * vL);
                    };

                    float hXM_L, hXM_R, hXP_L, hXP_R, hZM_L, hZM_R, hZP_L, hZP_R;
                    float fHxM, fHuXM, fHvXM, fHxP, fHuXP, fHvXP;
                    float fHzM, fHvZM, fHuZM, fHzP, fHvZP, fHuZP;
                    flux1D(xm.h, uXm, vXm, xm.bedY, c.h, uC, vC, c.bedY, hXM_L, hXM_R, fHxM, fHuXM, fHvXM);
                    flux1D(c.h, uC, vC, c.bedY, xp.h, uXp, vXp, xp.bedY, hXP_L, hXP_R, fHxP, fHuXP, fHvXP);
                    flux1D(zm.h, vZm, uZm, zm.bedY, c.h, vC, uC, c.bedY, hZM_L, hZM_R, fHzM, fHvZM, fHuZM);
                    flux1D(c.h, vC, uC, c.bedY, zp.h, vZp, uZp, zp.bedY, hZP_L, hZP_R, fHzP, fHvZP, fHuZP);
                    (void)hXM_L; (void)hXP_R; (void)hZM_L; (void)hZP_R;

                    float hNew = c.h - subDt * invDx * ((fHxP - fHxM) + (fHzP - fHzM));
                    float huNew = c.hu - subDt * invDx * ((fHuXP - fHuXM) + (fHuZP - fHuZM));
                    float hvNew = c.hv - subDt * invDx * ((fHvXP - fHvXM) + (fHvZP - fHvZM));

                    // Exact well-balanced Audusse (2004) bed-slope source term (lake-at-rest = 0 to machine precision).
                    huNew += halfDtInvDx * g * (hXP_L * hXP_L - hXM_R * hXM_R);
                    hvNew += halfDtInvDx * g * (hZP_L * hZP_L - hZM_R * hZM_R);

                    VoxelWaveCell out = c;
                    if (!std::isfinite(hNew) || !std::isfinite(huNew) || !std::isfinite(hvNew) || hNew <= float(DryEps)) {
                        out.h = 0.0f;
                        out.hu = 0.0f;
                        out.hv = 0.0f;
                        out.foam = std::max(0.0f, c.foam - subDt * 0.35f);
                        if (out.sediment < 0.005f) {
                            out.sediment = 0.0f;
                            out.sedimentMat = Material::Air;
                        }
                    } else {
                        hNew = std::min(hNew, float(MaxFluxDepth));
                        // Implicit Manning bottom friction (n = 0.025) for stability on shallow swash sheets.
                        const float invH = 1.0f / hNew;
                        float uN = std::clamp(huNew * invH, -float(MaxFlowSpeed), float(MaxFlowSpeed));
                        float vN = std::clamp(hvNew * invH, -float(MaxFlowSpeed), float(MaxFlowSpeed));
                        const float spd = std::hypot(uN, vN);
                        const float fric = 1.0f / (1.0f + subDt * g * 0.000625f * spd / std::pow(std::max(hNew, 0.05f), 1.333f));
                        uN *= fric;
                        vN *= fric;
                        out.h = hNew;
                        out.hu = hNew * uN;
                        out.hv = hNew * vN;

                        // Upwind advection of foam & material-typed suspended sediment + wave-breaking foam production.
                        const float ux = uN * subDt * invDx;
                        const float vz = vN * subDt * invDx;
                        const VoxelWaveCell& donorX = ux >= 0.0f ? xm : xp;
                        const VoxelWaveCell& donorZ = vz >= 0.0f ? zm : zp;
                        float foamN = c.foam - std::abs(ux) * (c.foam - donorX.foam) - std::abs(vz) * (c.foam - donorZ.foam);
                        float sedN = c.sediment - std::abs(ux) * (c.sediment - donorX.sediment) - std::abs(vz) * (c.sediment - donorZ.sediment);
                        Material sedMat = c.sedimentMat;
                        if (sedN <= 1e-4f) {
                            sedN = 0.0f;
                            sedMat = Material::Air;
                        } else if (sedMat == Material::Air || c.sediment < 0.05f) {
                            const float inX = std::abs(ux) * donorX.sediment;
                            const float inZ = std::abs(vz) * donorZ.sediment;
                            if (inX >= inZ && donorX.sedimentMat != Material::Air) sedMat = donorX.sedimentMat;
                            else if (donorZ.sedimentMat != Material::Air) sedMat = donorZ.sedimentMat;
                        }

                        const float gradEta = std::hypot(etaXp - etaXm, etaZp - etaZm) * (0.5f * invDx);
                        const float celerity = std::sqrt(g * std::max(hNew, 0.08f));
                        const float froude = spd / std::max(celerity, 0.25f);
                        // McCowan (1894) breaking / bore roller aeration & 3D overhanging "surfer" crest barrel launch!
                        const bool breaking = (gradEta > 0.42f && hNew > 0.14f) || (froude > 0.85f && gradEta > 0.24f);
                        if (breaking) {
                            foamN = std::min(1.0f, foamN + subDt * (1.8f * gradEta + 0.6f * froude));
                            if (canSpawnBarrels && localBarrels.size() < 24 && hNew > 0.28f && spd > 1.1f) {
                                const float peel = std::min(0.18f, hNew * 0.22f);
                                out.h -= peel;
                                out.hu = out.h * uN;
                                out.hv = out.h * vN;
                                localBarrels.push_back({{
                                    float(cellWorldX(st, i)),
                                    c.bedY + out.h + 0.06f,
                                    float(cellWorldZ(st, j)),
                                    uN * 1.35f,
                                    0.65f,
                                    vN * 1.35f,
                                    peel,
                                    (out.flags & FlagOcean) != 0,
                                    (out.flags & FlagSaline) != 0,
                                }, k, uN, vN});
                            }
                        }
                        out.foam = std::clamp(foamN * std::exp(-subDt * 0.18f), 0.0f, 1.0f);
                        out.sediment = std::clamp(sedN, 0.0f, 4.0f);
                        out.sedimentMat = sedMat;

                        // Inherit ocean/saline flags when water floods a previously dry beach cell.
                        if (c.h <= float(DryEps)) {
                            const uint8_t donorFlags = (xm.h > xp.h && xm.h > zm.h && xm.h > zp.h) ? xm.flags
                                                     : (xp.h > zm.h && xp.h > zp.h) ? xp.flags
                                                     : (zm.h > zp.h) ? zm.flags : zp.flags;
                            out.flags = (out.flags & (FlagValid | FlagDeepFloor)) | (donorFlags & (FlagOcean | FlagSaline));
                        }
                    }
                    dst[k] = out;
                }
            }
        }
    });

    // Deterministically merge per-strip breaking barrels and refund any cap-overflow peel back to `dst`.
    for (int strip = 0; strip < kStrips; ++strip) {
        for (const PendingBarrel& pb : stripBarrels[size_t(strip)]) {
            if (st.barrels.size() < MaxBarrels) {
                st.barrels.push_back(pb.barrel);
            } else {
                VoxelWaveCell& cell = dst[pb.cellIdx];
                cell.h = std::min(float(MaxFluxDepth), cell.h + pb.barrel.height);
                cell.hu = cell.h * pb.u;
                cell.hv = cell.h * pb.v;
            }
        }
    }

    // Copy untouched outer border ring before swapping.
    for (int i = 0; i < N; ++i) {
        dst[idxOf(i, 0)] = src[idxOf(i, 0)];
        dst[idxOf(i, N - 1)] = src[idxOf(i, N - 1)];
        dst[idxOf(0, i)] = src[idxOf(0, i)];
        dst[idxOf(N - 1, i)] = src[idxOf(N - 1, i)];
    }
    st.cells.swap(st.scratch);

    // Advance continuous ballistic 3D overhanging wave barrels & re-deposit conserved volume on splashdown!
    size_t write = 0;
    for (size_t bIdx = 0; bIdx < st.barrels.size(); ++bIdx) {
        VoxelWaveBarrel b = st.barrels[bIdx];
        b.vy -= g * subDt;
        b.x += b.vx * subDt;
        b.y += b.vy * subDt;
        b.z += b.vz * subDt;
        const int ni = int(std::floor(double(b.x) / st.cellEdge)) - st.originX;
        const int nj = int(std::floor(double(b.z) / st.cellEdge)) - st.originZ;
        if (ni < 1 || ni >= N - 1 || nj < 1 || nj >= N - 1) continue; // left active window
        VoxelWaveCell& target = st.cells[idxOf(ni, nj)];
        const float surfY = target.bedY + target.h;
        if (b.y <= surfY + 0.02f) {
            target.h = std::min(float(MaxFluxDepth), target.h + b.height);
            target.hu += b.height * b.vx * 0.7f;
            target.hv += b.height * b.vz * 0.7f;
            target.foam = std::min(1.0f, target.foam + 0.65f);
            if (target.h > float(DryEps) && !(target.flags & (FlagOcean | FlagSaline))) {
                target.flags |= (b.openOcean ? FlagOcean : 0) | (b.saline ? FlagSaline : 0);
            }
            if (outSplashdowns.size() < 48) outSplashdowns.push_back(b);
            continue;
        }
        st.barrels[write++] = b;
    }
    st.barrels.resize(write);
}

} // namespace

void injectVoxelWaveWake(VoxelWaveState& state, Position pos, Position vel, double radiusM, double impulseScale) {
    if (!state.initialized || !state.hasWater || state.cells.size() != size_t(N * N)) return;
    const int ci = int(std::floor(pos[0] / state.cellEdge)) - state.originX;
    const int cj = int(std::floor(pos[2] / state.cellEdge)) - state.originZ;
    const int rad = std::clamp(int(std::ceil(radiusM / state.cellEdge)), 1, 5);
    for (int dj = -rad; dj <= rad; ++dj) {
        const int j = cj + dj;
        if (j <= 1 || j >= N - 2) continue;
        for (int di = -rad; di <= rad; ++di) {
            const int i = ci + di;
            if (i <= 1 || i >= N - 2) continue;
            const double dist = std::hypot(double(di), double(dj)) * state.cellEdge;
            if (dist > radiusM) continue;
            VoxelWaveCell& c = state.cells[idxOf(i, j)];
            if (c.h <= float(DryEps)) continue;
            const float w = float((1.0 - dist / std::max(radiusM, 0.1)) * impulseScale);
            const float dirX = dist > 1e-3 ? float((double(di) * state.cellEdge) / dist) : 0.0f;
            const float dirZ = dist > 1e-3 ? float((double(dj) * state.cellEdge) / dist) : 0.0f;
            const float splash = std::clamp(float(std::abs(vel[1])) * 0.35f, 0.0f, 2.5f);
            c.hu += c.h * (float(vel[0]) * 0.45f + dirX * splash) * w;
            c.hv += c.h * (float(vel[2]) * 0.45f + dirZ * splash) * w;
            c.foam = std::min(1.0f, c.foam + w * (0.25f + 0.15f * splash));
        }
    }
}

void stepVoxelWaveRing(Game& game, VoxelWaveState& st, double dt, double calendarSeconds,
                       const VoxelWaveState* parentOuter) {
    const planet::PlanetSummary pMeta = planet::planetMeta(game.nature.sphere.planet);
    if (!pMeta.hasOcean && game.water.bricks.empty()) {
        if (st.hasWater) ++st.meshRevision;
        st.hasWater = false;
        st.barrels.clear();
        return;
    }

    const double stepDt = 1.0 / double(std::max(st.stepHz, 1));
    st.accumulator += std::clamp(dt, 0.0, 0.1);
    if (st.accumulator < stepDt) return;
    st.accumulator = std::fmod(st.accumulator, stepDt);
    ++st.stepCount;
    const auto stepStart = std::chrono::steady_clock::now();
    const bool wasWet = st.hasWater;
    const bool sampleSubVoxels = st.enableBarrelsAndErosion;
    core::Workers* crew = game.nature.crew ? &*game.nature.crew : nullptr;

    scrollOrInitGrid(game, st, calendarSeconds);

    // 1. Refresh perimeter sponge boundary & rotating interior bed rows in parallel (picks up player digs/dikes).
    std::atomic<bool> anyWet{!st.barrels.empty()};
    const int bedRow = int(st.stepCount % uint64_t(N));
    runParallel(crew, N, 8, [&](int jBegin, int jEnd) {
        planet::QueryHint hint{};
        CellCache<const TerrainChunk> chunkCache;
        bool localWet = false;
        for (int j = jBegin; j < jEnd; ++j) {
            const double wz = cellWorldZ(st, j);
            const bool jSponge = j < SpongeCells || j >= N - SpongeCells;
            for (int i = 0; i < N; ++i) {
                const bool iSponge = i < SpongeCells || i >= N - SpongeCells;
                VoxelWaveCell& c = st.cells[idxOf(i, j)];
                if (jSponge || iSponge) {
                    const double wx = cellWorldX(st, i);
                    BoundaryForcing f = sampleBoundaryForcing(game, pMeta, chunkCache, wx, wz, calendarSeconds, hint, sampleSubVoxels);
                    if (parentOuter && f.wet) {
                        sampleOuterRingForcing(*parentOuter, wx, wz, f);
                    }
                    const bool deepFloor = f.wet && (f.bedY < f.meanSurfaceY - VirtualFloorDepth);
                    const double effBedY = deepFloor ? (f.meanSurfaceY - VirtualFloorDepth) : f.bedY;
                    c.bedY = float(effBedY);
                    c.flags = FlagValid | (f.openOcean ? FlagOcean : 0) | (f.saline ? FlagSaline : 0)
                            | (deepFloor ? FlagDeepFloor : 0);
                    const int edgeDist = std::min({i, N - 1 - i, j, N - 1 - j});
                    const float alpha = edgeDist == 0 ? 1.0f : (edgeDist == 1 ? 0.75f : 0.35f);
                    const float targetH = f.wet ? float(std::clamp(f.surfaceY - effBedY, 0.0, MaxFluxDepth)) : 0.0f;
                    const float targetHu = targetH * float(std::clamp(f.velX, -MaxFlowSpeed, MaxFlowSpeed));
                    const float targetHv = targetH * float(std::clamp(f.velZ, -MaxFlowSpeed, MaxFlowSpeed));
                    c.h = std::lerp(c.h, targetH, alpha);
                    c.hu = std::lerp(c.hu, targetHu, alpha);
                    c.hv = std::lerp(c.hv, targetHv, alpha);
                } else if (sampleSubVoxels && j == bedRow && !(c.flags & FlagDeepFloor)) {
                    const double wx = cellWorldX(st, i);
                    const float newBed = float(sampleBedElevation(game, chunkCache, wx, wz, double(c.bedY)));
                    if (std::abs(newBed - c.bedY) > 1e-4f) {
                        // Material-first volume conservation: keep `c.h` unchanged when bed rises or lowers
                        // so raised dikes physically displace water outward and dug canals fill via SWE fluxes.
                        c.bedY = newBed;
                    }
                }
                if (c.h > float(DryEps)) localWet = true;
            }
        }
        if (localWet) anyWet.store(true, std::memory_order_relaxed);
    });
    st.hasWater = anyWet.load(std::memory_order_relaxed);
    if (!st.hasWater) {
        if (wasWet) ++st.meshRevision;
        st.lastStepMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();
        return;
    }

    // 2. Inject 80 kg player wake on the inner 1/16 ring when wading or swimming.
    if (st.enableBarrelsAndErosion) {
        const Position feet = game.physics.feet();
        const Position pVel = game.physics.velocity();
        const double pSpd = std::hypot(pVel[0], pVel[1], pVel[2]);
        if (!game.flying && pSpd > 0.35) {
            injectVoxelWaveWake(st, feet, pVel, 0.75, 0.35);
        }
    }

    // 3. Advance CFL-safe shallow-water + continuous 3D breaking-barrel substeps in parallel.
    const int nSub = std::max(st.substeps, 1);
    const float subDt = float(stepDt / double(nSub));
    std::vector<VoxelWaveBarrel> splashdowns;
    for (int s = 0; s < nSub; ++s) {
        stepShallowWaterSubstep(st, subDt, crew, splashdowns);
    }

    if (!st.enableBarrelsAndErosion) {
        ++st.meshRevision;
        st.lastStepMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();
        return;
    }

    // 4. Spawn synchronized forward-moving 1/16 foam spray cubes on barrel splashdowns, barrel crests & surf +
    //    material-conserving Shields (1936) 1/16 bed erosion & re-deposition (32 cells/step budget).
    for (const VoxelWaveBarrel& b : splashdowns) {
        if (game.water.foam.size() >= 384) break;
        game.water.foam.push_back({
            {double(b.x), double(b.y) + 0.04, double(b.z)},
            {double(b.vx) * 1.05, 1.35, double(b.vz) * 1.05},
            0.044f, 0.38, 0.38,
        });
        if (game.water.foam.size() < 384) {
            game.water.foam.push_back({
                {double(b.x) - double(b.vx) * 0.02, double(b.y) + 0.06, double(b.z) - double(b.vz) * 0.02},
                {double(b.vx) * 0.85, 1.65, double(b.vz) * 0.85},
                0.038f, 0.32, 0.32,
            });
        }
    }
    for (const VoxelWaveBarrel& b : st.barrels) {
        if (game.water.foam.size() >= 384) break;
        game.water.foam.push_back({
            {double(b.x), double(b.y) + double(b.height) + 0.03, double(b.z)},
            {double(b.vx) * 1.03, std::max(0.45, double(b.vy) + 0.35), double(b.vz) * 1.03},
            0.042f, 0.36, 0.36,
        });
    }

    std::unordered_set<Cell, CellHash> dirtyCover;
    int erosionBudget = 32;
    for (int k = 0; k < 64 && erosionBudget > 0; ++k) {
        const uint64_t h = (st.stepCount * 2654435761ULL + uint64_t(k) * 2246822519ULL);
        const int i = SpongeCells + int(h % uint64_t(N - 2 * SpongeCells));
        const int j = SpongeCells + int((h >> 16) % uint64_t(N - 2 * SpongeCells));
        VoxelWaveCell& c = st.cells[idxOf(i, j)];
        if (c.h <= float(DryEps)) continue;

        const double wx = cellWorldX(st, i);
        const double wz = cellWorldZ(st, j);
        if (c.foam > 0.72f && game.water.foam.size() < 384) {
            const float u = c.hu / std::max(c.h, 0.05f);
            const float v = c.hv / std::max(c.h, 0.05f);
            game.water.foam.push_back({
                {wx, double(c.bedY + c.h) + 0.04, wz},
                {double(u) * 1.02, 0.85 + 0.55 * double(c.foam), double(v) * 1.02},
                0.040f, 0.36, 0.36,
            });
        }

        // Shields (1936) 1/16 hydraulic bed erosion & slow-water sediment deposition (skip virtual deep floor):
        if (c.flags & FlagDeepFloor) continue;
        const float spd = std::hypot(c.hu, c.hv) / std::max(c.h, 0.05f);
        Cell bedCell = cellAt({wx, double(c.bedY) - 0.04, wz});
        if (!known(game.world, chunkOf(bedCell))) continue;
        if (materialAt(game.world, bedCell) == Material::Air) {
            // Cover >= 6/16 raises bedY into the Air voxel above the supporting voxel; step down cleanly.
            bedCell = bedCell - Cell{0, 1, 0};
            if (!known(game.world, chunkOf(bedCell))) continue;
        }
        if (!known(game.world, chunkOf(bedCell + Cell{0, 1, 0}))) continue;
        SurfaceCover cov = coverAt(game.world.cover, bedCell);
        // Physical wave wetting: water in contact with 1/16 porous cover saturates its pores directly.
        if (cov.steps > 0 && cov.thermal == 0 && !material::voxelIsMolten(cov.material) && cov.moisture < 245) {
            const uint8_t prevBucket = uint8_t(cov.moisture >> 5);
            cov.moisture = 248;
            setCover(game.world.cover, bedCell, cov);
            if (uint8_t(cov.moisture >> 5) != prevBucket) {
                dirtyCoverChunkAndBorders(game, dirtyCover, bedCell);
            }
        }
        const Material bedMat = cov.steps ? cov.material : materialAt(game.world, bedCell);
        const double uCrit = shieldsCriticalSpeedMs(bedMat);
        if (spd > float(uCrit) && c.sediment < 3.5f) {
            if (cov.steps > 0) {
                SurfaceCover taken{};
                const SurfaceCover rem = stripSurfaceCover(cov, 1, taken);
                setCover(game.world.cover, bedCell, rem);
                game.coverProjection.projected.erase(bedCell);
                if (taken.material == Material::Snow) {
                    // Snow melts into liquid water (~450/1000 SWE density ratio) — never alchemizes into sand!
                    c.h = std::min(float(MaxFluxDepth), c.h + float(double(VoxelToWaveArea) * CoverStepHeight * 0.45));
                } else {
                    if (c.sedimentMat == Material::Air || c.sediment < VoxelToWaveArea) {
                        c.sedimentMat = taken.material;
                    }
                    c.sediment += VoxelToWaveArea;
                }
                c.bedY -= float(double(VoxelToWaveArea) * CoverStepHeight);
                dirtyCoverChunkAndBorders(game, dirtyCover, bedCell);
                --erosionBudget;
            }
        } else if (c.sediment >= VoxelToWaveArea && c.sedimentMat != Material::Air && spd < 0.48f
                   && coverSupportedBy(materialAt(game.world, bedCell), c.sedimentMat)
                   && materialAt(game.world, bedCell + Cell{0, 1, 0}) == Material::Air) {
            if (int(cov.steps) + 1 < CoverSteps) {
                const SurfaceCover next = mergeSurfaceCover(cov, c.sedimentMat, 1, 0, 248);
                setCover(game.world.cover, bedCell, next);
                game.coverProjection.projected.erase(bedCell);
                c.sediment -= VoxelToWaveArea;
                if (c.sediment < 0.01f) {
                    c.sediment = 0.0f;
                    c.sedimentMat = Material::Air;
                }
                c.bedY += float(double(VoxelToWaveArea) * CoverStepHeight);
                dirtyCoverChunkAndBorders(game, dirtyCover, bedCell);
                --erosionBudget;
            }
        }
    }
    for (const Cell ck : dirtyCover) {
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
            game.view.queue.push_back(ck);
        }
    }
    // Update per-cell Schmitt-trigger hysteresis quantized height (0.72 step switch threshold) so calm
    // micro-ripples hovering near a quantization midpoint never flicker plates back and forth at 30 Hz.
    if (st.quantCache.size() != size_t(N * N)) st.quantCache.assign(size_t(N * N), QuantUnset);
    const double qUnit = CoverStepHeight * double(std::max(st.quantSteps, 1));
    for (size_t k = 0; k < size_t(N * N); ++k) {
        const VoxelWaveCell& c = st.cells[k];
        if (!std::isfinite(c.h) || !std::isfinite(c.bedY) || c.h <= float(DryEps)) {
            st.quantCache[k] = QuantUnset;
            continue;
        }
        const double raw = (double(c.bedY) + double(c.h)) / qUnit;
        const int32_t prev = st.quantCache[k];
        if (prev == QuantUnset || std::abs(raw - double(prev)) > 0.72) {
            st.quantCache[k] = int32_t(std::floor(raw + 0.5));
        }
    }
    ++st.meshRevision;
    st.lastStepMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepStart).count();
}

void stepVoxelWaveField(Game& game, double dt, double calendarSeconds) {
    stepVoxelWaveRing(game, game.outerVoxelWaves, dt, calendarSeconds, nullptr);
    stepVoxelWaveRing(game, game.voxelWaves, dt, calendarSeconds,
                      game.outerVoxelWaves.hasWater ? &game.outerVoxelWaves : nullptr);
}

std::optional<VoxelWaveMesh> meshVoxelWaveField(const VoxelWaveState& state,
                                                const std::array<double, 4>* holeBounds) {
    if (!state.initialized || !state.hasWater || state.cells.size() != size_t(N * N)) return std::nullopt;

    // Anchor vertical mesh origin to the actual mean wet water elevation (not player feet) so
    // flying high above water never overflows int16 local plane coordinates.
    double etaSum = 0.0;
    int wetCount = 0;
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const VoxelWaveCell& c = state.cells[idxOf(i, j)];
            if (!std::isfinite(c.h) || !std::isfinite(c.bedY) || c.h <= float(DryEps)) continue;
            etaSum += double(c.bedY) + double(c.h);
            ++wetCount;
        }
    }
    if (wetCount == 0 && state.barrels.empty()) return std::nullopt;
    const double meanEta = wetCount > 0 ? (etaSum / double(wetCount)) : double(state.barrels.front().y);
    const int meshBaseY = int(std::floor(meanEta / VoxelWaveYEdge));

    VoxelWaveMesh out;
    out.revision = state.meshRevision;
    out.cellEdge = state.cellEdge;
    out.homeCells = {state.originX, meshBaseY, state.originZ};
    out.minX = double(state.originX) * state.cellEdge;
    out.maxX = double(state.originX + N) * state.cellEdge;
    out.minZ = double(state.originZ) * state.cellEdge;
    out.maxZ = double(state.originZ + N) * state.cellEdge;
    // Initialize dry texels with neutral (0, 0) slope in B/A (128, 128) so shoreline bilinear filtering never tilts.
    out.opticsRgba.resize(size_t(N * N * 4));
    for (size_t p = 0; p < size_t(N * N); ++p) {
        out.opticsRgba[p * 4 + 0] = 0u;
        out.opticsRgba[p * 4 + 1] = 0u;
        out.opticsRgba[p * 4 + 2] = 128u;
        out.opticsRgba[p * 4 + 3] = 128u;
    }

    // Three optic buckets: [0] open marine ocean, [1] freshwater river/lake, [2] saline inland pool.
    std::array<VoxelWaveBucket, 3> buckets{{
        {{}, true, true},
        {{}, false, false},
        {{}, false, true},
    }};

    std::vector<int> qTop(size_t(N * N), -1000000);
    std::vector<uint8_t> cellBucket(size_t(N * N), 0);
    const int qStep = std::max(state.quantSteps, 1);
    const double invTwoDx = 0.5 / state.cellEdge;
    // Skip only outer cells whose entire [min, max] footprint lies inside the inner ring hole; straddling
    // boundary cells stay meshed and are pixel-clipped in Water.frag.slang so no sub-cell gap ever opens.
    const auto cellInsideHole = [&](int ci, int cj) -> bool {
        if (!holeBounds) return false;
        const double x0 = double(state.originX + ci) * state.cellEdge;
        const double z0 = double(state.originZ + cj) * state.cellEdge;
        return x0 >= (*holeBounds)[0] && (x0 + state.cellEdge) <= (*holeBounds)[1] &&
               z0 >= (*holeBounds)[2] && (z0 + state.cellEdge) <= (*holeBounds)[3];
    };

    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const size_t k = idxOf(i, j);
            const VoxelWaveCell& c = state.cells[k];
            if (!std::isfinite(c.h) || !std::isfinite(c.bedY) || c.h <= float(DryEps)) continue;
            const double eta = double(c.bedY) + double(c.h);
            // Pack true physical SWE surface slope (dEta/dx, dEta/dz) into B/A for zero-cheat optical shading.
            const auto wetEtaAt = [&](int ni, int nj) {
                if (ni < 0 || ni >= N || nj < 0 || nj >= N) return eta;
                const VoxelWaveCell& nb = state.cells[idxOf(ni, nj)];
                return (std::isfinite(nb.h) && std::isfinite(nb.bedY) && nb.h > float(DryEps))
                    ? (double(nb.bedY) + double(nb.h)) : eta;
            };
            const float dEtaDx = float((wetEtaAt(i + 1, j) - wetEtaAt(i - 1, j)) * invTwoDx);
            const float dEtaDz = float((wetEtaAt(i, j + 1) - wetEtaAt(i, j - 1)) * invTwoDx);
            out.opticsRgba[k * 4 + 0] = uint8_t(std::clamp(c.foam, 0.0f, 1.0f) * 255.0f + 0.5f);
            out.opticsRgba[k * 4 + 1] = uint8_t(std::clamp(c.sediment / 1.25f, 0.0f, 1.0f) * 255.0f + 0.5f);
            out.opticsRgba[k * 4 + 2] = uint8_t(std::clamp(dEtaDx * 0.5f + 0.5f, 0.0f, 1.0f) * 255.0f + 0.5f);
            out.opticsRgba[k * 4 + 3] = uint8_t(std::clamp(dEtaDz * 0.5f + 0.5f, 0.0f, 1.0f) * 255.0f + 0.5f);

            if (cellInsideHole(i, j)) continue;
            int step16{};
            if (state.quantCache.size() == size_t(N * N) && state.quantCache[k] != QuantUnset) {
                step16 = int(state.quantCache[k]) * qStep - meshBaseY * CoverSteps;
            } else {
                const double qUnit = CoverStepHeight * double(qStep);
                step16 = int(std::floor(eta / qUnit + 0.5)) * qStep - meshBaseY * CoverSteps;
            }
            if (step16 < -480000 || step16 > 480000) continue; // keep int16 voxelY strictly within [-30000, 30000]
            qTop[k] = step16;
            cellBucket[k] = uint8_t(bucketIndex(c.flags));
        }
    }

    // 1. Emit exposed vertical 1/16 wave step risers (+/-X, +/-Z) BEFORE +Y top faces so closer
    // front-facing risers write depth first and depth-reject occluded trough tops (no shallow double-blend).
    const int16_t baseWaterWord = packMaterialThermal(Material::Water, 1);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const size_t k = idxOf(i, j);
            const int s = qTop[k];
            if (s <= -999999) continue;
            const VoxelWaveCell& c = state.cells[k];
            const int bedStep = int(std::floor(double(c.bedY) / CoverStepHeight)) - meshBaseY * CoverSteps;
            const int16_t matWord = baseWaterWord;
            FaceMesh& dst = buckets[cellBucket[k]].faces;

            const auto emitRiserQuad = [&](int axis, int sign, int plane, int fixedCoord, int vy, int spanY, uint16_t covWord) {
                if (vy < -30000 || vy > 30000 || spanY <= 0 || vy + spanY > 30000) return;
                if (axis == 0) {
                    dst.insert(dst.end(), {0, int16_t(sign), int16_t(plane), int16_t(vy), int16_t(fixedCoord), int16_t(spanY), 1, matWord, int16_t(covWord)});
                } else {
                    dst.insert(dst.end(), {2, int16_t(sign), int16_t(plane), int16_t(fixedCoord), int16_t(vy), 1, int16_t(spanY), matWord, int16_t(covWord)});
                }
            };
            const auto emitRiser = [&](int axis, int sign, int plane, int fixedCoord, int nbStep) {
                // Cap vertical riser skirt to 0.5 m (64 steps) so abyssal ocean beds never spawn giant curtains.
                const int loStep = std::max({bedStep, nbStep, s - 64});
                if (loStep >= s) return;
                const int vLo = floorDiv(loStep, CoverSteps);
                const int vHi = floorDiv(s - 1, CoverSteps);
                if (vLo == vHi) {
                    const int b = loStep - vLo * CoverSteps;
                    const int t = s - vLo * CoverSteps;
                    const uint16_t covWord = (b == 0 && t == CoverSteps) ? 0 : coverFace(b, t);
                    emitRiserQuad(axis, sign, plane, fixedCoord, vLo, 1, covWord);
                    return;
                }
                const int b0 = loStep - vLo * CoverSteps;
                int fullLo = vLo;
                if (b0 > 0) {
                    emitRiserQuad(axis, sign, plane, fixedCoord, vLo, 1, coverFace(b0, CoverSteps));
                    fullLo = vLo + 1;
                }
                const int t1 = s - vHi * CoverSteps;
                int fullHi = vHi + 1;
                if (t1 < CoverSteps) {
                    emitRiserQuad(axis, sign, plane, fixedCoord, vHi, 1, coverFace(0, t1));
                    fullHi = vHi;
                }
                if (fullHi > fullLo) {
                    emitRiserQuad(axis, sign, plane, fixedCoord, fullLo, fullHi - fullLo, 0);
                }
            };
            const auto nbStepAt = [&](int ni, int nj) {
                if (ni < 0 || ni >= N || nj < 0 || nj >= N) return s;
                const size_t nk = idxOf(ni, nj);
                const int ns = qTop[nk];
                if (ns > -999999) return ns;
                // Do not drop vertical curtains into an inner ring's cut-out hole!
                if (cellInsideHole(ni, nj)) return s;
                const float nbBed = state.cells[nk].bedY;
                if (!std::isfinite(nbBed)) return s;
                return int(std::floor(double(nbBed) / CoverStepHeight)) - meshBaseY * CoverSteps;
            };
            emitRiser(0, -1, i,     j, nbStepAt(i - 1, j));
            emitRiser(0, +1, i + 1, j, nbStepAt(i + 1, j));
            emitRiser(2, -1, j,     i, nbStepAt(i, j - 1));
            emitRiser(2, +1, j + 1, i, nbStepAt(i, j + 1));
        }
    }

    // 2. Greedy-merged +Y 1/16 water top faces per optic bucket (foam/turbidity sampled from 160x160 optics texture).
    std::vector<uint8_t> visited(size_t(N * N), 0);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            const size_t k = idxOf(i, j);
            if (visited[k] || qTop[k] <= -999999) continue;
            const int s = qTop[k];
            const uint8_t bId = cellBucket[k];
            const auto same = [&](int ci, int cj) {
                const size_t ck = idxOf(ci, cj);
                return !visited[ck] && qTop[ck] == s && cellBucket[ck] == bId;
            };
            int w = 1;
            while (i + w < N && same(i + w, j)) ++w;
            int d = 1;
            while (j + d < N) {
                bool ok = true;
                for (int di = 0; di < w; ++di) {
                    if (!same(i + di, j + d)) { ok = false; break; }
                }
                if (!ok) break;
                ++d;
            }
            for (int dj = 0; dj < d; ++dj)
                for (int di = 0; di < w; ++di)
                    visited[idxOf(i + di, j + dj)] = 1;

            const int voxelY = floorDiv(s, CoverSteps);
            if (voxelY < -30000 || voxelY > 30000) continue;
            const int frac16 = s - voxelY * CoverSteps;
            const uint16_t covWord = frac16 > 0 ? coverFace(0, frac16) : 0;
            buckets[bId].faces.insert(buckets[bId].faces.end(), {
                1, 1, int16_t(voxelY), int16_t(j), int16_t(i), int16_t(d), int16_t(w), baseWaterWord, int16_t(covWord)
            });
        }
    }

    // 3. 3D overhanging "surfer" wave crest barrel geometry (real curling crest over open air!).
    const int16_t foamWord = packMaterialThermal(Material::Water, 63);
    for (const VoxelWaveBarrel& b : state.barrels) {
        if (!std::isfinite(b.x) || !std::isfinite(b.y) || !std::isfinite(b.z) || b.height <= 0.02f) continue;
        const int bi = int(std::floor(double(b.x) / state.cellEdge)) - state.originX;
        const int bj = int(std::floor(double(b.z) / state.cellEdge)) - state.originZ;
        if (bi < 0 || bi >= N || bj < 0 || bj >= N) continue;
        const int ovBot = int(std::floor(double(b.y) / VoxelWaveYEdge)) - meshBaseY;
        const int ovTop = std::max(ovBot + 1, int(std::ceil(double(b.y + b.height) / VoxelWaveYEdge)) - meshBaseY);
        const int spanY = ovTop - ovBot;
        if (ovBot < -30000 || ovTop > 30000 || spanY <= 0 || spanY > 64) continue;
        const int bId = b.openOcean ? 0 : (b.saline ? 2 : 1);
        FaceMesh& dst = buckets[bId].faces;
        dst.insert(dst.end(), {1,  1, int16_t(ovTop), int16_t(bj), int16_t(bi), 1, 1, foamWord, 0});
        dst.insert(dst.end(), {1, -1, int16_t(ovBot), int16_t(bj), int16_t(bi), 1, 1, foamWord, 0});
        dst.insert(dst.end(), {0, -1, int16_t(bi),     int16_t(ovBot), int16_t(bj), int16_t(spanY), 1, foamWord, 0});
        dst.insert(dst.end(), {0,  1, int16_t(bi + 1), int16_t(ovBot), int16_t(bj), int16_t(spanY), 1, foamWord, 0});
        dst.insert(dst.end(), {2, -1, int16_t(bj),     int16_t(bi), int16_t(ovBot), 1, int16_t(spanY), foamWord, 0});
        dst.insert(dst.end(), {2,  1, int16_t(bj + 1), int16_t(bi), int16_t(ovBot), 1, int16_t(spanY), foamWord, 0});
    }

    for (auto& bucket : buckets) {
        if (!bucket.faces.empty()) out.buckets.push_back(std::move(bucket));
    }
    if (out.buckets.empty()) return std::nullopt;
    return out;
}

std::optional<VoxelWaveSample> sampleVoxelWaveSurface(const VoxelWaveState& state, double x, double z) {
    if (!state.initialized || !state.hasWater || state.cells.size() != size_t(N * N)) return std::nullopt;
    const int i = int(std::floor(x / state.cellEdge)) - state.originX;
    const int j = int(std::floor(z / state.cellEdge)) - state.originZ;
    if (i < 0 || i >= N || j < 0 || j >= N) return std::nullopt;
    const VoxelWaveCell& c = state.cells[idxOf(i, j)];
    if (!std::isfinite(c.h) || !std::isfinite(c.bedY) || !std::isfinite(c.hu) || !std::isfinite(c.hv)) return std::nullopt;
    if (c.h <= float(DryEps)) return std::nullopt;
    const double invH = 1.0 / double(c.h);
    return VoxelWaveSample{
        double(c.bedY) + double(c.h),
        double(c.h),
        std::clamp(double(c.hu) * invH, -MaxFlowSpeed, MaxFlowSpeed),
        std::clamp(double(c.hv) * invH, -MaxFlowSpeed, MaxFlowSpeed),
        std::clamp(c.foam, 0.0f, 1.0f),
        (c.flags & FlagOcean) != 0,
        (c.flags & FlagSaline) != 0,
    };
}

} // namespace derivean
