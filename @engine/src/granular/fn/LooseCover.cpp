// Cohesive 1/16 height-step deformable cover dynamics: 80 kg player foot pressure & impact
// footprints with lateral rim conservation, falling debris cratering, Bagnold (1941) aeolian
// threshold entrainment, and local angle-of-repose slumping (~340 lines).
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
constexpr double WindStepSeconds = 0.20;   // 5 Hz budgeted wind & 1/16 slope relaxation
constexpr size_t MaxLooseGrains = 512;     // cap airborne 1/16 dust/snow/sand particles

// Aeolian entrainment threshold speed (m/s at surface; Bagnold 1941): snow & volcanic ash lift
// around 4.5 m/s, dry silt/sand around 6.5 m/s, coarser gravel requires storm gusts (~11 m/s).
double windThresholdMs(Material m) {
    switch (m) {
        case Material::Snow:
        case Material::VolcanicAsh: return 4.5;
        case Material::Silt:        return 5.5;
        case Material::Sand:        return 6.5;
        case Material::Soil:
        case Material::Regolith:    return 9.5;
        case Material::Gravel:      return 11.0;
        default:                    return 1e9;
    }
}

// Effective bearing yield stress (Pa) under 80 kg boot contact (~21.8 kPa static on 0.036 m²):
// fresh snow (~9 kPa), volcanic ash (~12 kPa), wet mud (~14 kPa), dry sand (~24 kPa), soil (~36 kPa).
double bearingStrengthPa(Material m, bool wet) {
    if (sim::voxelIsMolten(m)) return 4500.0;
    switch (m) {
        case Material::Snow:        return wet ? 6500.0 : 9000.0;
        case Material::VolcanicAsh: return wet ? 9000.0 : 12000.0;
        case Material::Silt:        return wet ? 11000.0 : 21000.0;
        case Material::Clay:        return wet ? 13000.0 : 34000.0;
        case Material::Sand:        return wet ? 17000.0 : 24000.0;
        case Material::Soil:
        case Material::Moss:        return wet ? 14000.0 : 36000.0;
        case Material::Regolith:    return wet ? 18000.0 : 38000.0;
        case Material::Till:
        case Material::Gravel:      return wet ? 35000.0 : 62000.0;
        default:                    return 1e9;
    }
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

// Strips `amount` sixteenths of a deformable or molten material from exposed column top `top`.
bool stripDeformableSixteenths(Game& game, Cell top, int amount, bool allowMolten, Material& outMat,
                               uint8_t& outThermal, int& outTaken,
                               std::unordered_set<Cell, CellHash>& dirty, std::vector<Cell>& removedVoxels) {
    if (amount <= 0 || !known(game.world, chunkOf(top))) return false;
    const Cell above = top + Up;
    if (!known(game.world, chunkOf(above)) || materialAt(game.world, above) != Material::Air) return false;
    if (!allowMolten && waterAt(game.water, above) > 0) return false;

    const SurfaceCover cov = coverAt(game.world.cover, top);
    if (cov.steps > 0) {
        const bool ok = isLooseCoverMaterial(cov.material) || (allowMolten && sim::voxelIsMolten(cov.material));
        if (!ok) return false;
        const int taken = std::min<int>(amount, cov.steps);
        outMat = cov.material;
        outThermal = cov.thermal;
        outTaken = taken;
        const int rem = int(cov.steps) - taken;
        setCover(game.world.cover, top, rem > 0 ? SurfaceCover{cov.material, uint8_t(rem), cov.thermal} : SurfaceCover{});
        game.coverProjection.projected.erase(top);
        dirtyCoverNeighborhood(dirty, top);
        if (materialInfo(cov.material).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(top));
        return true;
    }

    const Material mat = materialAt(game.world, top);
    const bool ok = isLooseCoverMaterial(mat) || (allowMolten && sim::voxelIsMolten(mat));
    if (!ok) return false;
    const Cell below = top + Down;
    if (!known(game.world, chunkOf(below))) return false;
    const Material belowMat = materialAt(game.world, below);
    if (!coverSupportedBy(belowMat, mat)) return false;
    if (!allowMolten && waterAt(game.water, top) > 0) return false;

    const int taken = std::min(amount, CoverSteps - 1);
    const uint8_t therm = thermalAt(game.world.thermal, top);
    outMat = mat;
    outThermal = therm;
    outTaken = taken;
    setVoxel(game.world, top, Material::Air);
    setCover(game.world.cover, below, {mat, uint8_t(CoverSteps - taken), therm});
    game.coverProjection.projected.erase(below);
    if (sim::voxelIsMolten(mat)) wakeLavaCell(game.viscousLava, below);
    removedVoxels.push_back(top);
    dirtyCoverNeighborhood(dirty, below);
    if (materialInfo(mat).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(below));
    return true;
}

// Laterally displaces up to `steps` sixteenths onto open adjacent rim cells (conserving footprint mass).
int displaceToRim(Game& game, Cell center, Material mat, uint8_t thermal, int steps, uint64_t seed,
                  std::unordered_set<Cell, CellHash>& dirty) {
    int placed = 0;
    for (int k = 0; k < 4 && placed < steps; ++k) {
        const Cell side = Horizontal[(size_t(seed) + size_t(k)) & 3u];
        const Cell rim = center + side;
        if (!known(game.world, chunkOf(rim)) || !known(game.world, chunkOf(rim + Up))) continue;
        const Material rimMat = materialAt(game.world, rim);
        if (!coverSupportedBy(rimMat, mat)) continue;
        if (materialAt(game.world, rim + Up) != Material::Air || waterAt(game.water, rim + Up) > 0) continue;
        const SurfaceCover prev = coverAt(game.world.cover, rim);
        if (prev.steps && prev.material != mat) continue;
        const int room = (CoverSteps - 1) - int(prev.steps);
        if (room <= 0) continue;
        const int add = std::min(room, std::max(1, (steps - placed + 1) / 2));
        setCover(game.world.cover, rim, {mat, uint8_t(int(prev.steps) + add), thermal ? thermal : prev.thermal});
        game.coverProjection.projected.erase(rim);
        if (sim::voxelIsMolten(mat)) wakeLavaCell(game.viscousLava, rim);
        dirtyCoverNeighborhood(dirty, rim);
        if (materialInfo(mat).matter != Matter::Liquid) game.dirtyColliders.insert(chunkOf(rim));
        placed += add;
    }
    return placed;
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
                               bool onGround, bool landedHard, double landingSpeed, double gravityMs2, double dt) {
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
    const bool molten = sim::voxelIsMolten(surfMat);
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
    const double yieldStress = bearingStrengthPa(surfMat, wetGround);
    if (appliedStress < yieldStress) return;

    const bool standingStill = !landedHard && hSpeed < 0.25;
    // Standing motionless only settles soft/molten existing 1/16 cover (never continuously mines full
    // solid ground voxels underneath an idle player).
    if (standingStill && curCov.steps <= 2 && !molten) return;
    if (standingStill && !molten && bearingStrengthPa(surfMat, wetGround) > 15000.0) return;

    const double overload = appliedStress / std::max(yieldStress, 1000.0);
    const int stripSteps = std::clamp(int(std::round((overload - 0.85) * (landedHard ? 2.6 : 1.4))), 1, landedHard ? 5 : 3);
    const std::array<Cell, 5> footprint = landedHard
        ? std::array<Cell, 5>{center, center + Cell{1, 0, 0}, center + Cell{-1, 0, 0}, center + Cell{0, 0, 1}, center + Cell{0, 0, -1}}
        : std::array<Cell, 5>{center, center + Cell{1, 0, 0}, center, center, center};
    const int probes = landedHard ? 5 : (hSpeed > 1.2 ? 2 : 1);

    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;
    for (int i = 0; i < probes; ++i) {
        Material mat = Material::Air;
        uint8_t therm = 0;
        int taken = 0;
        if (!stripDeformableSixteenths(game, footprint[size_t(i)], stripSteps, true, mat, therm, taken, dirty, removed))
            continue;

        const uint64_t seed = ++st.windCursor ^ (uint64_t(uint32_t(center.x)) * 0x9e3779b1ULL);
        // Conserve majority of displaced 1/16 volume into raised lateral boot rims; kick remainder airborne.
        const int rimTarget = (hSpeed < 0.25 && !landedHard) ? taken : std::max(1, (taken * 2) / 3);
        const int rimPlaced = displaceToRim(game, footprint[size_t(i)], mat, therm, rimTarget, seed, dirty);
        const int kicked = taken - rimPlaced;
        if (kicked > 0 && game.sand.grains.size() < MaxLooseGrains) {
            const double rx = (hashUnit(seed) - 0.5) * 1.1;
            const double rz = (hashUnit(seed + 17) - 0.5) * 1.1;
            const Position launchPos = cellCenter(footprint[size_t(i)] + Up);
            const Position launchVel{
                -velocity[0] * 0.24 + wind[0] * 0.25 + rx,
                (landedHard ? 1.65 : 0.85) + 0.35 * hashUnit(seed + 31),
                -velocity[2] * 0.24 + wind[2] * 0.25 + rz,
            };
            launchSandGrain(game.sand, launchPos, launchVel, mat, uint8_t(kicked));
        }
    }
    flushLooseDirty(game, dirty, removed);
}

void disturbCoverByDebris(Game& game, Position impactCenter, double massKg, double speedMs) {
    if (massKg < 15.0 || speedMs < 2.2) return;
    Cell center = cellAt({impactCenter[0], impactCenter[1] - 0.08, impactCenter[2]});
    if (known(game.world, chunkOf(center)) && materialAt(game.world, center) == Material::Air) {
        center = center + Down;
    }
    if (!known(game.world, chunkOf(center))) return;

    const SurfaceCover curCov = coverAt(game.world.cover, center);
    const Material surfMat = curCov.steps ? curCov.material : materialAt(game.world, center);
    const bool molten = sim::voxelIsMolten(surfMat);
    if (!isLooseCoverMaterial(surfMat) && !molten) return;
    // Dynamic impact stress (~momentum/dt over footprint ~0.08 m²) must exceed material bearing strength.
    const double impactStress = (massKg * speedMs) / (0.08 * 0.06);
    if (impactStress < bearingStrengthPa(surfMat, false) * (curCov.steps > 0 ? 1.0 : 2.5)) return;

    const double impulse = std::clamp(std::sqrt(massKg * speedMs * 0.02), 1.0, 5.0);
    const int stripSteps = std::clamp(int(std::round(impulse)), 1, 5);
    const std::array<Cell, 5> area{center, center + Cell{1, 0, 0}, center + Cell{-1, 0, 0},
                                   center + Cell{0, 0, 1}, center + Cell{0, 0, -1}};
    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;
    for (int i = 0; i < 5; ++i) {
        Material mat = Material::Air;
        uint8_t therm = 0;
        int taken = 0;
        if (!stripDeformableSixteenths(game, area[size_t(i)], stripSteps, true, mat, therm, taken, dirty, removed))
            continue;
        const uint64_t seed = ++game.looseCover.windCursor ^ uint64_t(i * 131);
        const int rimPlaced = displaceToRim(game, area[size_t(i)], mat, therm, std::max(1, taken / 2), seed, dirty);
        const int kicked = taken - rimPlaced;
        if (kicked > 0 && game.sand.grains.size() < MaxLooseGrains) {
            const double angle = hashUnit(seed) * 6.2831853;
            const double spd = 0.8 + 0.35 * std::min(speedMs, 10.0);
            launchSandGrain(game.sand, cellCenter(area[size_t(i)] + Up),
                            {std::cos(angle) * spd, 1.1 + 0.25 * std::min(speedMs, 10.0), std::sin(angle) * spd},
                            mat, uint8_t(kicked));
        }
    }
    flushLooseDirty(game, dirty, removed);
}

void stepWindLooseCover(Game& game, Position feet, Position wind, double dt) {
    auto& st = game.looseCover;
    st.windAccumulator += std::clamp(dt, 0.0, 0.25);
    if (st.windAccumulator < WindStepSeconds) return;
    st.windAccumulator = std::fmod(st.windAccumulator, WindStepSeconds);

    const double windSpeed = std::hypot(wind[0], wind[2]);
    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;

    // 1. Aeolian entrainment of exposed 1/16 snow/ash/sand/silt grains when wind exceeds threshold.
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
            if (!isLooseCoverMaterial(mat) || windSpeed < windThresholdMs(mat)) continue;

            Material takenMat = Material::Air;
            uint8_t therm = 0;
            int taken = 0;
            if (!stripDeformableSixteenths(game, *top, 1, false, takenMat, therm, taken, dirty, removed)) continue;

            const Position pos = cellCenter(*top + Up);
            const double lift = 0.65 + 0.08 * std::min(windSpeed, 20.0);
            const Position vel{
                wind[0] * 0.65 + (hashUnit(h + 3) - 0.5) * 0.8,
                lift,
                wind[2] * 0.65 + (hashUnit(h + 11) - 0.5) * 0.8,
            };
            launchSandGrain(game.sand, pos, vel, takenMat, uint8_t(taken));
        }
    }

    // 2. Local 1/16 angle-of-repose slumping on existing loose SurfaceCover piles near the player.
    if (!game.world.cover.empty()) {
        constexpr int MaxRelaxPerStep = 48;
        constexpr int MaxCandidates = 96;
        std::vector<std::pair<Cell, SurfaceCover>> candidates;
        candidates.reserve(MaxCandidates);
        const Cell playerChunk = chunkOf(cellAt(feet));
        for (int dy = -2; dy <= 2 && int(candidates.size()) < MaxCandidates; ++dy) {
            for (int dz = -3; dz <= 3 && int(candidates.size()) < MaxCandidates; ++dz) {
                for (int dx = -3; dx <= 3 && int(candidates.size()) < MaxCandidates; ++dx) {
                    const Cell ck = playerChunk + Cell{dx, dy, dz};
                    const auto it = game.world.cover.find(ck);
                    if (it == game.world.cover.end()) continue;
                    for (const auto& [idx, sc] : it->second) {
                        if (sc.steps >= 6 && isLooseCoverMaterial(sc.material)) {
                            candidates.push_back({ck * ChunkSide + coverOffset(idx), sc});
                            if (int(candidates.size()) >= MaxCandidates) break;
                        }
                    }
                }
            }
        }
        int relaxed = 0;
        for (const auto& [surface, sc] : candidates) {
            if (relaxed >= MaxRelaxPerStep) break;
            const SurfaceCover cur = coverAt(game.world.cover, surface);
            if (cur.steps < 6 || cur.material != sc.material) continue;
            const int myLevel = surface.y * CoverSteps + int(cur.steps);
            Cell bestDst{};
            int bestDrop = 5;
            bool found = false;
            for (const Cell side : Horizontal) {
                const Cell nb = surface + side;
                if (!known(game.world, chunkOf(nb)) || !known(game.world, chunkOf(nb + Up))) continue;
                const Material nbMat = materialAt(game.world, nb);
                const Matter nbPhase = materialInfo(nbMat).matter;
                if (nbPhase != Matter::Solid && nbPhase != Matter::Granular) continue;
                if (materialAt(game.world, nb + Up) != Material::Air || waterAt(game.water, nb + Up) > 0) continue;
                const SurfaceCover nbCov = coverAt(game.world.cover, nb);
                if (nbCov.steps && nbCov.material != cur.material) continue;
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
            setCover(game.world.cover, surface, {cur.material, uint8_t(cur.steps - 1), cur.thermal});
            setCover(game.world.cover, bestDst, {cur.material, uint8_t(dstCov.steps + 1), cur.thermal});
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

} // namespace derivean
