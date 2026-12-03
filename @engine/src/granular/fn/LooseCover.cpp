// Cohesive 1/16 height-step deformable cover dynamics: 80 kg player foot pressure & impact
// footprints with lateral rim & mixture conservation, falling debris cratering, Bagnold (1941)
// moisture-coupled aeolian entrainment, unsaturated capillary cohesion vs mud liquefaction
// (Fredlund & Rahardjo 1993; Mitarai & Nori 2006), pore moisture wicking/evaporation, and
// snow-in-mixture thawing (Warren & Wiscombe 1980) (635 lines).
#include "granular/type/LooseCover.hpp"
#include "game/type/Game.hpp"
#include "game/type/TerrainCover.hpp"
#include "game/type/WorldProjection.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_set>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr Cell Down{0, -1, 0};
constexpr std::array<Cell, 4> Horizontal{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}};
constexpr double WindStepSeconds = 0.20;      // 5 Hz budgeted wind & 1/16 slope relaxation
constexpr double MoistureStepSeconds = 0.20;  // 5 Hz budgeted pore moisture, wicking, evaporation & snow thaw
constexpr size_t MaxLooseGrains = 512;        // cap airborne 1/16 dust/snow/sand particles

// Aeolian entrainment threshold speed (m/s at surface; Bagnold 1941) strengthened by capillary
// moisture bridges in damp granular beds (Mitarai & Nori 2006).
double windThresholdMs(Material m, float moisture) {
    double base = 1e9;
    switch (m) {
        case Material::Snow:
        case Material::VolcanicAsh: base = 4.5; break;
        case Material::Silt:        base = 5.5; break;
        case Material::Sand:        base = 6.5; break;
        case Material::Soil:
        case Material::Regolith:    base = 9.5; break;
        case Material::Gravel:      base = 11.0; break;
        default:                    return 1e9;
    }
    return base * (1.0 + 1.85 * double(std::clamp(moisture, 0.0f, 1.0f)));
}

double dryBearingStrengthPa(Material m) {
    if (material::voxelIsMolten(m)) return 4500.0;
    switch (m) {
        case Material::Snow:        return 9000.0;
        case Material::VolcanicAsh: return 12000.0;
        case Material::Silt:        return 21000.0;
        case Material::Sand:        return 24000.0;
        case Material::Clay:        return 34000.0;
        case Material::Soil:
        case Material::Moss:        return 36000.0;
        case Material::Regolith:    return 38000.0;
        case Material::Till:
        case Material::Gravel:      return 62000.0;
        default:                    return 1e9;
    }
}

bool isCohesionlessSandLike(Material m) {
    return m == Material::Sand || m == Material::Silt || m == Material::VolcanicAsh || m == Material::Gravel;
}

// Effective bearing yield stress (Pa) under 80 kg boot contact (~21.8 kPa static on 0.036 m²):
// blends primary + secondary constituents, strengthens damp sand via capillary cohesion
// (Fredlund & Rahardjo 1993), softens saturated mud/slush, and freezes wet ground below -1 °C.
double bearingStrengthPa(SurfaceCover sc, Material fallbackMat, bool ambientWet, double airTempC) {
    const Material m1 = sc.steps ? sc.material : fallbackMat;
    if (material::voxelIsMolten(m1)) return 4500.0;
    double dry = dryBearingStrengthPa(m1);
    if (dry > 1e8) return 1e9;
    if (sc.steps > 0 && sc.secondarySteps > 0 && sc.secondary != Material::Air) {
        const double f2 = double(coverMixFrac(sc));
        const double dry2 = dryBearingStrengthPa(sc.secondary);
        if (dry2 < 1e8) dry = dry * (1.0 - f2) + dry2 * f2;
    }
    const double wet = std::max(double(coverMoistureFrac(sc)), ambientWet ? 0.50 : 0.0);
    if (wet <= 0.01) return dry;
    if (airTempC < -1.0) {
        // Frozen pore ice binds soil/sand into rigid crust.
        return dry * (1.0 + 1.40 * wet);
    }
    if (isCohesionlessSandLike(m1)) {
        // Unsaturated capillary bridges peak near ~25-45% saturation (+16% firmness);
        // oversaturation (> 60%) loses suction and liquefies downward (-38%).
        if (wet <= 0.45) {
            const double peak = std::sin((wet / 0.45) * 3.14159265);
            return dry * (1.0 + 0.16 * peak);
        }
        const double sat = (wet - 0.45) / 0.55;
        return dry * (1.0 - 0.38 * sat);
    }
    // Cohesive fine soils, clay, moss & snow soften monotonically into mud / wet slush.
    return dry * (1.0 - 0.58 * wet);
}

// Angle-of-repose drop threshold in 1/16 height steps (Mitarai & Nori 2006; Fredlund & Rahardjo 1993):
// dry sand slumps at drop > 5, damp sand holds steep castles up to drop > 9, saturated mud spreads at drop > 2.
int reposeDropThreshold(SurfaceCover sc, double airTempC) {
    const double wet = double(coverMoistureFrac(sc));
    if (airTempC < -1.0 && wet > 0.25) return 12; // frozen crust resists slumping
    if (isCohesionlessSandLike(sc.material)) {
        if (wet >= 0.12 && wet <= 0.55) return 9;
        if (wet > 0.72) return 3;
        return 5;
    }
    if (sc.material == Material::Soil || sc.material == Material::Clay || sc.material == Material::Moss) {
        if (wet > 0.72) return 2; // saturated mud flows flat
        if (wet > 0.35) return 4;
        return 6;
    }
    return 5;
}

inline double hashUnit(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return double(x & 0xFFFFFFu) / double(0x1000000u);
}

void dirtyCoverNeighborhood(std::unordered_set<Cell, CellHash>& dirty, Cell surface) {
    const Cell ck = chunkOf(surface);
    dirty.insert(ck);
    const Cell local = surface - ck * ChunkSide;
    if (local.x == 0) dirty.insert(ck - Cell{1, 0, 0});
    if (local.x == ChunkSide - 1) dirty.insert(ck + Cell{1, 0, 0});
    if (local.z == 0) dirty.insert(ck - Cell{0, 0, 1});
    if (local.z == ChunkSide - 1) dirty.insert(ck + Cell{0, 0, 1});
}

// Strips `amount` sixteenths of a deformable or molten material from exposed column top `top`,
// conserving constituent mixture & pore moisture in both `outTaken` and the remaining cover.
bool stripDeformableSixteenths(Game& game, Cell top, int amount, bool allowMolten, SurfaceCover& outTaken,
                               std::unordered_set<Cell, CellHash>& dirty, std::vector<Cell>& removedVoxels) {
    outTaken = SurfaceCover{};
    if (amount <= 0 || !known(game.world, chunkOf(top))) return false;
    const Cell above = top + Up;
    if (!known(game.world, chunkOf(above)) || materialAt(game.world, above) != Material::Air) return false;
    if (!allowMolten && waterAt(game.water, above) > 0) return false;

    const SurfaceCover cov = coverAt(game.world.cover, top);
    if (cov.steps > 0) {
        const bool ok = isLooseCoverMaterial(cov.material) || (allowMolten && material::voxelIsMolten(cov.material));
        if (!ok) return false;
        const SurfaceCover rem = stripSurfaceCover(cov, amount, outTaken);
        if (outTaken.steps == 0) return false;
        setCover(game.world.cover, top, rem);
        game.coverProjection.projected.erase(top);
        dirtyCoverNeighborhood(dirty, top);
        if (materialInfo(cov.material).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(top));
        return true;
    }

    const Material mat = materialAt(game.world, top);
    const bool ok = isLooseCoverMaterial(mat) || (allowMolten && material::voxelIsMolten(mat));
    if (!ok) return false;
    const Cell below = top + Down;
    if (!known(game.world, chunkOf(below))) return false;
    const Material belowMat = materialAt(game.world, below);
    if (!coverSupportedBy(belowMat, mat)) return false;
    if (!allowMolten && waterAt(game.water, top) > 0) return false;

    const int taken = std::min(amount, CoverSteps - 1);
    const uint8_t therm = thermalAt(game.world.thermal, top);
    const bool ambientWet = !material::voxelIsMolten(mat) && therm == 0
        && (waterAt(game.water, top) > 0 || game.waterEnv.rainRateMs > 1e-7);
    const uint8_t initMoist = ambientWet ? 140 : 0;
    outTaken = {mat, uint8_t(taken), therm, Material::Air, 0, initMoist};
    setVoxel(game.world, top, Material::Air);
    setCover(game.world.cover, below, {mat, uint8_t(CoverSteps - taken), therm, Material::Air, 0, initMoist});
    game.coverProjection.projected.erase(below);
    if (material::voxelIsMolten(mat)) wakeLavaCell(game.viscousLava, below);
    removedVoxels.push_back(top);
    dirtyCoverNeighborhood(dirty, below);
    if (materialInfo(mat).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(below));
    return true;
}

// Laterally displaces up to `maxSteps` sixteenths from `parcel` onto open adjacent rim cells,
// mutating `parcel` in place to hold the exact unplaced remainder (strict constituent conservation!).
int displaceToRim(Game& game, Cell center, SurfaceCover& parcel, int maxSteps, uint64_t seed,
                  std::unordered_set<Cell, CellHash>& dirty) {
    int placed = 0;
    for (int k = 0; k < 4 && placed < maxSteps && parcel.steps > 0; ++k) {
        const Cell side = Horizontal[(size_t(seed) + size_t(k)) & 3u];
        const Cell rim = center + side;
        if (!known(game.world, chunkOf(rim)) || !known(game.world, chunkOf(rim + Up))) continue;
        const Material rimMat = materialAt(game.world, rim);
        if (!coverSupportedBy(rimMat, parcel.material)) continue;
        if (materialAt(game.world, rim + Up) != Material::Air || waterAt(game.water, rim + Up) > 0) continue;
        const SurfaceCover prev = coverAt(game.world.cover, rim);
        if (prev.steps && !isLooseCoverMaterial(prev.material) && !material::voxelIsMolten(prev.material)) continue;
        const int room = (CoverSteps - 1) - int(prev.steps);
        if (room <= 0) continue;
        const int add = std::min({room, int(parcel.steps), std::max(1, (maxSteps - placed + 1) / 2)});
        SurfaceCover slice{};
        parcel = stripSurfaceCover(parcel, add, slice);
        const SurfaceCover merged = mergeSurfaceCover(
            prev, slice.material, int(slice.steps), slice.thermal, slice.moisture,
            slice.secondary, int(slice.secondarySteps));
        setCover(game.world.cover, rim, merged);
        game.coverProjection.projected.erase(rim);
        if (material::voxelIsMolten(merged.material)) wakeLavaCell(game.viscousLava, rim);
        dirtyCoverNeighborhood(dirty, rim);
        if (materialInfo(merged.material).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(rim));
        placed += add;
    }
    return placed;
}

// Gathers non-empty cover chunks around `playerChunk`, prioritizing the player's own chunk first
// and rotating remaining chunks with `cursor` so multi-chunk fields never starve nearby terrain.
std::vector<Cell> collectNearbyCoverChunks(const TerrainCover& cover, Cell playerChunk, uint64_t cursor) {
    std::vector<Cell> chunks;
    chunks.reserve(32);
    for (int dy = -2; dy <= 2; ++dy) {
        for (int dz = -3; dz <= 3; ++dz) {
            for (int dx = -3; dx <= 3; ++dx) {
                const Cell ck = playerChunk + Cell{dx, dy, dz};
                const auto it = cover.find(ck);
                if (it != cover.end() && !it->second.empty()) chunks.push_back(ck);
            }
        }
    }
    if (chunks.size() > 1) {
        std::sort(chunks.begin(), chunks.end(), [&](Cell a, Cell b) {
            const int da = std::abs(a.x - playerChunk.x) + std::abs(a.y - playerChunk.y) + std::abs(a.z - playerChunk.z);
            const int db = std::abs(b.x - playerChunk.x) + std::abs(b.y - playerChunk.y) + std::abs(b.z - playerChunk.z);
            return da < db;
        });
        // Keep the nearest ring (<= 1 chunk from player) at the front, rotate outer ring fairly each tick.
        auto outer = std::find_if(chunks.begin(), chunks.end(), [&](Cell c) {
            return std::abs(c.x - playerChunk.x) + std::abs(c.y - playerChunk.y) + std::abs(c.z - playerChunk.z) > 1;
        });
        if (outer != chunks.end() && std::distance(outer, chunks.end()) > 1) {
            const ptrdiff_t span = std::distance(outer, chunks.end());
            std::rotate(outer, outer + ptrdiff_t(cursor % uint64_t(span)), chunks.end());
        }
    }
    return chunks;
}

void flushLooseDirty(Game& game, const std::unordered_set<Cell, CellHash>& dirty, const std::vector<Cell>& removed) {
    if (!removed.empty()) markTerrainChanged(game, removed);
    for (const Cell ck : dirty) {
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
            game.view.queue.push_back(ck);
        }
    }
}

} // namespace

bool isLooseCoverMaterial(Material material) {
    switch (material) {
        case Material::Snow:
        case Material::Sand:
        case Material::Silt:
        case Material::VolcanicAsh:
        case Material::Gravel:
        case Material::Soil:
        case Material::Clay:
        case Material::Till:
        case Material::Regolith:
        case Material::Moss:
            return true;
        default:
            return false;
    }
}

void disturbLooseCoverByPlayer(Game& game, Position feet, Position velocity, Position wind,
                               bool onGround, bool landedHard, double landingSpeed, double gravityMs2,
                               double dt, double airTempC) {
    if (!onGround || game.flying || game.held) return;

    const double hSpeed = std::hypot(velocity[0], velocity[2]);
    auto& st = game.looseCover;
    const double stepDt = std::clamp(dt, 0.0, 0.05);
    st.stepDistance += (hSpeed > 0.25 ? hSpeed : 0.35) * stepDt;
    const double strideTrigger = hSpeed > 0.25 ? 0.38 : 0.45;
    const bool stride = st.stepDistance >= strideTrigger;
    if (!landedHard && !stride) return;
    if (stride) st.stepDistance = std::fmod(st.stepDistance, strideTrigger);

    Cell center = cellAt({feet[0], feet[1] - 0.05, feet[2]});
    if (known(game.world, chunkOf(center)) && materialAt(game.world, center) == Material::Air) {
        center = center + Down;
    }
    if (!known(game.world, chunkOf(center))) return;

    const SurfaceCover curCov = coverAt(game.world.cover, center);
    const Material surfMat = curCov.steps ? curCov.material : materialAt(game.world, center);
    const bool molten = material::voxelIsMolten(surfMat);
    if (!isLooseCoverMaterial(surfMat) && !molten) return;

    const bool rainingHere = game.waterEnv.rainRateMs > 1e-7
        || (game.waterEnv.rainAt && game.waterEnv.rainAt(center) > 1e-7);
    const bool wetGround = waterAt(game.water, center) > 0 || waterAt(game.water, center + Up) > 0 || rainingHere;
    const double g = std::clamp(gravityMs2, 1.0, 40.0);
    const double staticStress = (double(PlayerMass) * g) / double(PlayerFootArea); // ~21.8 kPa at 1g
    const double dynamicFactor = landedHard
        ? (1.6 + std::clamp(std::abs(landingSpeed), 0.0, 18.0) * 0.65)
        : (hSpeed > 0.25 ? (1.35 + 0.14 * std::min(hSpeed, 9.0)) : 1.0);
    const double appliedStress = staticStress * dynamicFactor;
    const double yieldStress = bearingStrengthPa(curCov, surfMat, wetGround, airTempC);
    if (appliedStress < yieldStress) return;

    const bool standingStill = !landedHard && hSpeed < 0.25;
    if (standingStill && curCov.steps <= 2 && !molten) return;
    if (standingStill && !molten && yieldStress > 15000.0) return;

    const double overload = appliedStress / std::max(yieldStress, 1000.0);
    const int stripSteps = std::clamp(int(std::round((overload - 0.85) * (landedHard ? 2.6 : 1.4))), 1, landedHard ? 5 : 3);
    const std::array<Cell, 5> footprint = landedHard
        ? std::array<Cell, 5>{center, center + Cell{1, 0, 0}, center + Cell{-1, 0, 0}, center + Cell{0, 0, 1}, center + Cell{0, 0, -1}}
        : std::array<Cell, 5>{center, center + Cell{1, 0, 0}, center, center, center};
    const int probes = landedHard ? 5 : (hSpeed > 1.2 ? 2 : 1);

    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;
    for (int i = 0; i < probes; ++i) {
        SurfaceCover taken{};
        if (!stripDeformableSixteenths(game, footprint[size_t(i)], stripSteps, true, taken, dirty, removed))
            continue;

        const uint64_t seed = ++st.windCursor ^ (uint64_t(uint32_t(center.x)) * 0x9e3779b1ULL);
        const int rimTarget = (hSpeed < 0.25 && !landedHard) ? int(taken.steps) : std::max(1, (int(taken.steps) * 2) / 3);
        // `displaceToRim` mutates `taken` in place to hold the exact unplaced remainder (no constituent duplication).
        displaceToRim(game, footprint[size_t(i)], taken, rimTarget, seed, dirty);
        if (taken.steps > 0 && game.sand.grains.size() < MaxLooseGrains) {
            const double rx = (hashUnit(seed) - 0.5) * 1.1;
            const double rz = (hashUnit(seed + 17) - 0.5) * 1.1;
            const Position launchPos = cellCenter(footprint[size_t(i)] + Up);
            const Position launchVel{
                -velocity[0] * 0.24 + wind[0] * 0.25 + rx,
                (landedHard ? 1.65 : 0.85) + 0.35 * hashUnit(seed + 31),
                -velocity[2] * 0.24 + wind[2] * 0.25 + rz,
            };
            launchSandGrain(game.sand, launchPos, launchVel, taken.material, taken.steps,
                            taken.moisture, taken.secondary, taken.secondarySteps, taken.thermal);
        }
    }
    flushLooseDirty(game, dirty, removed);
}

void disturbCoverByDebris(Game& game, Position impactCenter, double massKg, double speedMs, double airTempC) {
    if (massKg < 15.0 || speedMs < 2.2) return;
    Cell center = cellAt({impactCenter[0], impactCenter[1] - 0.08, impactCenter[2]});
    if (known(game.world, chunkOf(center)) && materialAt(game.world, center) == Material::Air) {
        center = center + Down;
    }
    if (!known(game.world, chunkOf(center))) return;

    const SurfaceCover curCov = coverAt(game.world.cover, center);
    const Material surfMat = curCov.steps ? curCov.material : materialAt(game.world, center);
    const bool molten = material::voxelIsMolten(surfMat);
    if (!isLooseCoverMaterial(surfMat) && !molten) return;
    const double impactStress = (massKg * speedMs) / (0.08 * 0.06);
    if (impactStress < bearingStrengthPa(curCov, surfMat, false, airTempC) * (curCov.steps > 0 ? 1.0 : 2.5)) return;

    const double impulse = std::clamp(std::sqrt(massKg * speedMs * 0.02), 1.0, 5.0);
    const int stripSteps = std::clamp(int(std::round(impulse)), 1, 5);
    const std::array<Cell, 5> area{center, center + Cell{1, 0, 0}, center + Cell{-1, 0, 0},
                                   center + Cell{0, 0, 1}, center + Cell{0, 0, -1}};
    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;
    for (int i = 0; i < 5; ++i) {
        SurfaceCover taken{};
        if (!stripDeformableSixteenths(game, area[size_t(i)], stripSteps, true, taken, dirty, removed))
            continue;
        const uint64_t seed = ++game.looseCover.windCursor ^ uint64_t(i * 131);
        displaceToRim(game, area[size_t(i)], taken, std::max(1, int(taken.steps) / 2), seed, dirty);
        if (taken.steps > 0 && game.sand.grains.size() < MaxLooseGrains) {
            const double angle = hashUnit(seed) * 6.2831853;
            const double spd = 0.8 + 0.35 * std::min(speedMs, 10.0);
            launchSandGrain(game.sand, cellCenter(area[size_t(i)] + Up),
                            {std::cos(angle) * spd, 1.1 + 0.25 * std::min(speedMs, 10.0), std::sin(angle) * spd},
                            taken.material, taken.steps, taken.moisture,
                            taken.secondary, taken.secondarySteps, taken.thermal);
        }
    }
    flushLooseDirty(game, dirty, removed);
}

void stepWindLooseCover(Game& game, Position feet, Position wind, double dt, double airTempC) {
    auto& st = game.looseCover;
    st.windAccumulator += std::clamp(dt, 0.0, 0.25);
    if (st.windAccumulator < WindStepSeconds) return;
    st.windAccumulator = std::fmod(st.windAccumulator, WindStepSeconds);

    const double windSpeed = std::hypot(wind[0], wind[2]);
    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;

    // 1. Aeolian entrainment of exposed 1/16 snow/ash/sand/silt grains (capillary moisture raises threshold).
    if (windSpeed >= 4.5 && game.sand.grains.size() < MaxLooseGrains) {
        const Cell origin = cellAt(feet);
        constexpr int ProbesPerStep = 14;
        for (int p = 0; p < ProbesPerStep && game.sand.grains.size() < MaxLooseGrains; ++p) {
            const uint64_t h = ++st.windCursor;
            const int dx = int(std::floor((hashUnit(h * 1315423911ULL) - 0.5) * 280.0));
            const int dz = int(std::floor((hashUnit(h * 2654435761ULL + 7) - 0.5) * 280.0));
            const auto top = coverSurface(game, origin.x + dx, origin.z + dz);
            if (!top) continue;

            const SurfaceCover cov = coverAt(game.world.cover, *top);
            const Material mat = cov.steps ? cov.material : materialAt(game.world, *top);
            if (!isLooseCoverMaterial(mat) || windSpeed < windThresholdMs(mat, coverMoistureFrac(cov))) continue;

            SurfaceCover taken{};
            if (!stripDeformableSixteenths(game, *top, 1, false, taken, dirty, removed)) continue;

            const Position pos = cellCenter(*top + Up);
            const double lift = 0.65 + 0.08 * std::min(windSpeed, 20.0);
            const Position vel{
                wind[0] * 0.65 + (hashUnit(h + 3) - 0.5) * 0.8,
                lift,
                wind[2] * 0.65 + (hashUnit(h + 11) - 0.5) * 0.8,
            };
            launchSandGrain(game.sand, pos, vel, taken.material, taken.steps,
                            taken.moisture, taken.secondary, taken.secondarySteps, taken.thermal);
        }
    }

    // 2. Local 1/16 angle-of-repose slumping (fair per-chunk sampling starting at playerChunk).
    if (!game.world.cover.empty()) {
        constexpr int MaxRelaxPerStep = 48;
        constexpr int MaxCandidates = 96;
        std::vector<std::pair<Cell, SurfaceCover>> candidates;
        candidates.reserve(MaxCandidates);
        const Cell playerChunk = chunkOf(cellAt(feet));
        const std::vector<Cell> activeChunks = collectNearbyCoverChunks(game.world.cover, playerChunk, st.windCursor);
        const int perChunkCap = activeChunks.empty() ? 0 : std::max(8, MaxCandidates / int(activeChunks.size()));
        for (const Cell ck : activeChunks) {
            if (int(candidates.size()) >= MaxCandidates) break;
            const auto it = game.world.cover.find(ck);
            if (it == game.world.cover.end()) continue;
            int chunkPicked = 0;
            for (const auto& [idx, sc] : it->second) {
                if (sc.steps < 3 || !isLooseCoverMaterial(sc.material)) continue;
                if (it->second.size() > size_t(perChunkCap * 2) && ((uint64_t(idx) + st.windCursor) & 3u) != 0u) continue;
                candidates.push_back({ck * ChunkSide + coverOffset(idx), sc});
                if (++chunkPicked >= perChunkCap || int(candidates.size()) >= MaxCandidates) break;
            }
        }
        int relaxed = 0;
        for (const auto& [surface, sc] : candidates) {
            if (relaxed >= MaxRelaxPerStep) break;
            const SurfaceCover cur = coverAt(game.world.cover, surface);
            if (cur.steps < 3 || !isLooseCoverMaterial(cur.material)) continue;
            const int myLevel = surface.y * CoverSteps + int(cur.steps);
            const int threshold = reposeDropThreshold(cur, airTempC);
            Cell bestDst{};
            int bestDrop = threshold;
            bool found = false;
            for (const Cell side : Horizontal) {
                const Cell nb = surface + side;
                if (!known(game.world, chunkOf(nb)) || !known(game.world, chunkOf(nb + Up))) continue;
                const Material nbMat = materialAt(game.world, nb);
                const Matter nbPhase = materialInfo(nbMat).matter;
                if (nbPhase != Matter::Solid && nbPhase != Matter::Granular) continue;
                if (materialAt(game.world, nb + Up) != Material::Air || waterAt(game.water, nb + Up) > 0) continue;
                const SurfaceCover nbCov = coverAt(game.world.cover, nb);
                if (nbCov.steps && !isLooseCoverMaterial(nbCov.material)) continue;
                const int drop = myLevel - (nb.y * CoverSteps + int(nbCov.steps));
                if (drop > bestDrop) {
                    bestDrop = drop;
                    bestDst = nb;
                    found = true;
                }
            }
            if (!found) continue;
            const SurfaceCover dstCov = coverAt(game.world.cover, bestDst);
            if (dstCov.steps + 1 >= CoverSteps) continue;
            SurfaceCover moved{};
            const SurfaceCover left = stripSurfaceCover(cur, 1, moved);
            const SurfaceCover dstNext = mergeSurfaceCover(
                dstCov, moved.material, int(moved.steps), moved.thermal, moved.moisture,
                moved.secondary, int(moved.secondarySteps));
            setCover(game.world.cover, surface, left);
            setCover(game.world.cover, bestDst, dstNext);
            game.coverProjection.projected.erase(surface);
            game.coverProjection.projected.erase(bestDst);
            dirtyCoverNeighborhood(dirty, surface);
            dirtyCoverNeighborhood(dirty, bestDst);
            game.dirtyColliders.insert(chunkOf(surface));
            game.dirtyColliders.insert(chunkOf(bestDst));
            ++relaxed;
        }
    }
    flushLooseDirty(game, dirty, removed);
}

void stepCoverMoistureAndPhase(Game& game, Position feet, double airTempC, Position wind, double sunElev, double dt) {
    if (game.world.cover.empty()) return;
    auto& st = game.looseCover;
    st.moistureAccumulator += std::clamp(dt, 0.0, 0.25);
    if (st.moistureAccumulator < MoistureStepSeconds) return;
    const double stepDt = st.moistureAccumulator;
    st.moistureAccumulator = 0.0;

    const double windSpeed = std::hypot(wind[0], wind[2]);
    const double sunLoad = std::clamp(sunElev, 0.0, 1.0);
    const bool globalRain = game.waterEnv.rainRateMs > 1e-7;
    const Cell playerChunk = chunkOf(cellAt(feet));

    constexpr int MaxCellsPerStep = 64;
    std::vector<Cell> cells;
    cells.reserve(MaxCellsPerStep);
    const std::vector<Cell> activeChunks = collectNearbyCoverChunks(game.world.cover, playerChunk, st.windCursor);
    const int perChunkCap = activeChunks.empty() ? 0 : std::max(6, MaxCellsPerStep / int(activeChunks.size()));
    for (const Cell ck : activeChunks) {
        if (int(cells.size()) >= MaxCellsPerStep) break;
        const auto it = game.world.cover.find(ck);
        if (it == game.world.cover.end() || it->second.empty()) continue;
        int chunkPicked = 0;
        for (const auto& [idx, sc] : it->second) {
            if (sc.thermal > 0 || material::voxelIsMolten(sc.material)) continue;
            if (it->second.size() > size_t(perChunkCap * 2) && ((uint64_t(idx) + st.windCursor) & 3u) != 0u) continue;
            cells.push_back(ck * ChunkSide + coverOffset(idx));
            if (++chunkPicked >= perChunkCap || int(cells.size()) >= MaxCellsPerStep) break;
        }
    }
    ++st.windCursor;

    std::unordered_set<Cell, CellHash> dirty;
    for (const Cell surface : cells) {
        SurfaceCover sc = coverAt(game.world.cover, surface);
        if (sc.steps == 0 || sc.thermal > 0 || material::voxelIsMolten(sc.material)) continue;
        const SurfaceCover before = sc;
        const uint8_t prevMoistBucket = uint8_t(sc.moisture >> 5);

        // 1. Direct wetting from rain or standing/flowing voxel water contact.
        const bool cellRain = globalRain || (game.waterEnv.rainAt && game.waterEnv.rainAt(surface) > 1e-7);
        const bool waterContact = waterAt(game.water, surface) > 0 || waterAt(game.water, surface + Up) > 0;
        if (waterContact) {
            sc.moisture = 250;
        } else if (cellRain && airTempC > -0.5) {
            const double rateMmH = std::max(game.waterEnv.rainRateMs * 3.6e6, 2.0);
            const int gain = std::clamp(int(std::round(rateMmH * stepDt * 3.5)), 2, 36);
            sc.moisture = uint8_t(std::min(255, int(sc.moisture) + gain));
        }

        // 2. Snow-in-mixture & pure-snow thawing above 0.5 °C (Warren & Wiscombe 1980):
        //    dark soil/ash mixed into snow lowers albedo and accelerates solar melting;
        //    thawing snow converts directly into pore water, turning Snow + Soil into wet mud!
        const int snowSteps = coverSnowSteps(sc);
        if (snowSteps > 0 && airTempC > 0.5) {
            const double nonSnowFrac = double(int(sc.steps) - snowSteps) / double(sc.steps);
            const double dirtyBoost = 1.0 + 1.25 * nonSnowFrac;
            const double meltProb = std::clamp(
                (airTempC - 0.5) * (0.015 + 0.035 * sunLoad) * dirtyBoost * stepDt, 0.0, 1.0);
            const uint64_t h = (uint64_t(uint32_t(surface.x)) * 2654435761ULL)
                             ^ (uint64_t(uint32_t(surface.z)) * 2246822519ULL) ^ st.windCursor;
            if (hashUnit(h) < meltProb) {
                if (sc.material == Material::Snow) {
                    const int newSteps = int(sc.steps) - 1;
                    if (newSteps <= 0) {
                        sc = SurfaceCover{};
                    } else {
                        sc.steps = uint8_t(newSteps);
                        sc.moisture = uint8_t(std::min(255, int(sc.moisture) + 52));
                        sc = normalizeCover(sc);
                    }
                } else if (sc.secondary == Material::Snow && sc.secondarySteps > 0) {
                    sc.steps = uint8_t(int(sc.steps) - 1);
                    sc.secondarySteps = uint8_t(int(sc.secondarySteps) - 1);
                    sc.moisture = uint8_t(std::min(255, int(sc.moisture) + 64));
                    sc = normalizeCover(sc);
                }
            }
        }

        // 3. Step-weighted conservative capillary wicking from saturated pores into drier adjacent cover.
        if (sc.steps > 0 && sc.moisture > 140 && airTempC > -1.0) {
            const Cell side = Horizontal[(st.windCursor + uint64_t(surface.x + surface.z)) & 3u];
            const Cell nb = surface + side;
            if (known(game.world, chunkOf(nb))) {
                SurfaceCover nbCov = coverAt(game.world.cover, nb);
                if (nbCov.steps > 0 && nbCov.thermal == 0 && !material::voxelIsMolten(nbCov.material)
                    && int(sc.moisture) > int(nbCov.moisture) + 28) {
                    const int sSrc = int(sc.steps);
                    const int sDst = int(nbCov.steps);
                    const int diff = int(sc.moisture) - int(nbCov.moisture);
                    // Conserve step-weighted pore water volume: dSrc * sSrc >= dDst * sDst.
                    const int waterBudget = std::min((int(sc.moisture) * sSrc) / 6, (diff * std::min(sSrc, sDst)) / 4);
                    const int dDst = std::min(255 - int(nbCov.moisture), waterBudget / sDst);
                    const int dSrc = waterContact ? 0 : std::min(int(sc.moisture), (dDst * sDst + sSrc - 1) / sSrc);
                    if (dDst > 0) {
                        const uint8_t nbOldBucket = uint8_t(nbCov.moisture >> 5);
                        sc.moisture = uint8_t(std::max(0, int(sc.moisture) - dSrc));
                        nbCov.moisture = uint8_t(std::min(255, int(nbCov.moisture) + dDst));
                        setCover(game.world.cover, nb, nbCov);
                        if (uint8_t(nbCov.moisture >> 5) != nbOldBucket) {
                            dirtyCoverNeighborhood(dirty, nb);
                        }
                    }
                }
            }
        }

        // 4. Aerodynamic & solar evaporation drying (sublimation below -1 °C is ~10x slower; no forced -1/tick!).
        if (sc.steps > 0 && sc.moisture > 0 && !waterContact && !cellRain) {
            const double rate = airTempC < -1.0
                ? (0.04 + 0.08 * sunLoad + 0.01 * std::min(windSpeed, 18.0)) * stepDt
                : std::clamp((airTempC + 10.0) / 35.0, 0.12, 2.2)
                  * (0.45 + 0.12 * std::min(windSpeed, 18.0) + 0.85 * sunLoad) * stepDt * 6.0;
            const int whole = int(std::floor(rate));
            const double frac = rate - double(whole);
            const uint64_t eh = (uint64_t(uint32_t(surface.x)) * 1315423911ULL)
                              ^ (uint64_t(uint32_t(surface.z)) * 2654435761ULL) ^ (st.windCursor * 17ULL);
            const int loss = whole + (hashUnit(eh) < frac ? 1 : 0);
            if (loss > 0) sc.moisture = uint8_t(std::max(0, int(sc.moisture) - loss));
        }

        if (sc.steps != before.steps || sc.material != before.material || sc.secondary != before.secondary
            || sc.secondarySteps != before.secondarySteps || sc.moisture != before.moisture) {
            setCover(game.world.cover, surface, sc);
            // Re-mesh only when geometry, composition, or quantized 3-bit visual moisture tier changes!
            if (sc.steps != before.steps || sc.material != before.material || sc.secondary != before.secondary
                || sc.secondarySteps != before.secondarySteps || uint8_t(sc.moisture >> 5) != prevMoistBucket) {
                game.coverProjection.projected.erase(surface);
                dirtyCoverNeighborhood(dirty, surface);
                if (sc.steps != before.steps) game.dirtyColliders.insert(chunkOf(surface));
            }
        }
    }
    std::vector<Cell> none;
    flushLooseDirty(game, dirty, none);
}

} // namespace derivean
