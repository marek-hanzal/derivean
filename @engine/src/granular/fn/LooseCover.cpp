// Cohesive 1/16 height-step loose granular cover dynamics: player footstep/landing disturbance,
// Bagnold (1941) aeolian threshold entrainment, and local angle-of-repose slumping (~270 lines).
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
        case Material::Gravel:      return 11.0;
        default:                    return 1e9;
    }
}

inline double hashUnit(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return double(x & 0xFFFFFFu) / double(0x1000000u);
}

void dirtyCoverNeighborhood(Game& game, std::unordered_set<Cell, CellHash>& dirty, Cell surface) {
    const Cell ck = chunkOf(surface);
    dirty.insert(ck);
    const Cell local = surface - ck * ChunkSide;
    if (local.x == 0) dirty.insert(ck - Cell{1, 0, 0});
    if (local.x == ChunkSide - 1) dirty.insert(ck + Cell{1, 0, 0});
    if (local.z == 0) dirty.insert(ck - Cell{0, 0, 1});
    if (local.z == ChunkSide - 1) dirty.insert(ck + Cell{0, 0, 1});
}

// Strips `amount` sixteenths of a loose material from exposed column top `top`.
// If a SurfaceCover exists on `top`, reduces it; if `top` itself is a loose voxel with solid/granular
// support below, converts `top` into a `(16 - amount)/16` SurfaceCover on `top + Down`.
bool stripLooseSixteenths(Game& game, Cell top, int amount, Material& outMat, int& outTaken,
                          std::unordered_set<Cell, CellHash>& dirty, std::vector<Cell>& removedVoxels) {
    if (amount <= 0 || !known(game.world, chunkOf(top))) return false;
    if (materialAt(game.world, top + Up) != Material::Air || waterAt(game.water, top + Up) > 0) return false;

    const SurfaceCover cov = coverAt(game.world.cover, top);
    if (cov.steps > 0) {
        if (!isLooseCoverMaterial(cov.material)) return false;
        const int taken = std::min<int>(amount, cov.steps);
        outMat = cov.material;
        outTaken = taken;
        const int rem = int(cov.steps) - taken;
        setCover(game.world.cover, top, rem > 0 ? SurfaceCover{cov.material, uint8_t(rem), cov.thermal} : SurfaceCover{});
        dirtyCoverNeighborhood(game, dirty, top);
        return true;
    }

    const Material mat = materialAt(game.world, top);
    if (!isLooseCoverMaterial(mat)) return false;
    const Cell below = top + Down;
    if (!known(game.world, chunkOf(below))) return false;
    const Material belowMat = materialAt(game.world, below);
    const Matter belowPhase = materialInfo(belowMat).matter;
    if (belowPhase != Matter::Solid && belowPhase != Matter::Granular) return false;
    if (waterAt(game.water, top) > 0) return false;

    const int taken = std::min(amount, CoverSteps - 1);
    outMat = mat;
    outTaken = taken;
    setVoxel(game.world, top, Material::Air);
    setCover(game.world.cover, below, {mat, uint8_t(CoverSteps - taken), 0});
    removedVoxels.push_back(top);
    dirtyCoverNeighborhood(game, dirty, below);
    return true;
}

} // namespace

bool isLooseCoverMaterial(Material material) {
    switch (material) {
        case Material::Snow:
        case Material::Sand:
        case Material::Silt:
        case Material::VolcanicAsh:
        case Material::Gravel:
            return true;
        default:
            return false;
    }
}

void disturbLooseCoverByPlayer(Game& game, Position feet, Position velocity, Position wind,
                               bool onGround, bool landedHard, double dt) {
    if (!onGround || game.flying || game.held) return;
    if (game.sand.grains.size() >= MaxLooseGrains) return;

    const double hSpeed = std::hypot(velocity[0], velocity[2]);
    if (!landedHard && hSpeed < 1.35) return;

    auto& st = game.looseCover;
    st.stepDistance += hSpeed * std::clamp(dt, 0.0, 0.05);
    const bool stride = st.stepDistance >= 0.38;
    if (!landedHard && !stride) return;
    if (stride) st.stepDistance = std::fmod(st.stepDistance, 0.38);

    Cell center = cellAt({feet[0], feet[1] - 0.06, feet[2]});
    if (known(game.world, chunkOf(center)) && materialAt(game.world, center) == Material::Air) {
        center = center + Down;
    }
    std::unordered_set<Cell, CellHash> dirty;
    std::vector<Cell> removed;

    const int stripSteps = landedHard ? 3 : (hSpeed > 5.5 ? 2 : 1);
    const std::array<Cell, 3> footprint = landedHard
        ? std::array<Cell, 3>{center, center + Cell{1, 0, 0}, center + Cell{0, 0, 1}}
        : std::array<Cell, 3>{center, center, center};
    const int probes = landedHard ? 3 : 1;

    for (int i = 0; i < probes; ++i) {
        if (game.sand.grains.size() >= MaxLooseGrains) break;
        Material mat = Material::Air;
        int taken = 0;
        if (!stripLooseSixteenths(game, footprint[size_t(i)], stripSteps, mat, taken, dirty, removed)) continue;

        // Launch lightweight 1/16 airborne grain(s) kicked opposite player stride + drifted by wind.
        const uint64_t seed = ++st.windCursor ^ (uint64_t(uint32_t(center.x)) * 0x9e3779b1ULL);
        const double rx = (hashUnit(seed) - 0.5) * 1.1;
        const double rz = (hashUnit(seed + 17) - 0.5) * 1.1;
        const Position launchPos = cellCenter(footprint[size_t(i)] + Up);
        const Position launchVel{
            -velocity[0] * 0.22 + wind[0] * 0.25 + rx,
            (landedHard ? 1.85 : 0.95) + 0.35 * hashUnit(seed + 31),
            -velocity[2] * 0.22 + wind[2] * 0.25 + rz,
        };
        launchSandGrain(game.sand, launchPos, launchVel, mat, uint8_t(taken));
    }

    if (!removed.empty()) markTerrainChanged(game, removed);
    for (const Cell ck : dirty) {
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
            game.view.queue.push_back(ck);
        }
    }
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
            const int dx = int(std::floor((hashUnit(h * 1315423911ULL) - 0.5) * 280.0)); // +/-17.5 m in 12.5 cm cells
            const int dz = int(std::floor((hashUnit(h * 2654435761ULL + 7) - 0.5) * 280.0));
            const auto top = coverSurface(game, origin.x + dx, origin.z + dz);
            if (!top) continue;

            const SurfaceCover cov = coverAt(game.world.cover, *top);
            const Material mat = cov.steps ? cov.material : materialAt(game.world, *top);
            if (!isLooseCoverMaterial(mat)) continue;
            if (windSpeed < windThresholdMs(mat)) continue;

            Material takenMat = Material::Air;
            int taken = 0;
            if (!stripLooseSixteenths(game, *top, 1, takenMat, taken, dirty, removed)) continue;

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
    //    Probe bounded local chunk keys first and copy candidates before mutating `game.world.cover`
    //    so map insertion across chunk borders never invalidates active iterators.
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
            int bestDrop = 5; // require >= 6/16 step difference to slump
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
            dirtyCoverNeighborhood(game, dirty, surface);
            dirtyCoverNeighborhood(game, dirty, bestDst);
            ++relaxed;
        }
    }

    if (!removed.empty()) markTerrainChanged(game, removed);
    for (const Cell ck : dirty) {
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
            game.view.queue.push_back(ck);
        }
    }
}

} // namespace derivean
