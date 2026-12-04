// Cohesive per-voxel cellular viscous lava simulation: bounded round-robin awake ring, chunk
// thermal seeding, 6-neighbor Fourier conduction, Stefan-Boltzmann + wind radiative/convective
// cooling (Harris et al. 2007; Keszthelyi et al. 2003), crust solidification, and Hulme (1974)
// Bingham 1/16 height-step viscous slumping (~510 lines).
#include "granular/type/ViscousLava.hpp"
#include "game/type/Game.hpp"
#include "game/type/WorldProjection.hpp"
#include "material/constant/Materials.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/Terrain.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean {
namespace {

constexpr double LavaStepSeconds = 0.125;      // 8 Hz cellular thermal & viscous step
constexpr int MaxAwakeCellsPerStep = 768;      // strict per-step CPU budget near player
constexpr size_t MaxAwakeQueue = 8192;         // hard cap preventing unbounded awake growth on magma oceans
constexpr double ActiveRadiusM = 28.0;         // m active cellular simulation bubble around player
constexpr double StefanBoltzmann = 5.670374419e-8;
// Silicate lava surface cooling constants (Harris et al. 2007; Keszthelyi et al. 2003, docs/credits/volcanism.md).
constexpr double LavaEmissivity = 0.92;
constexpr double LavaHeatCapacity = 2.85e6;    // J/(m^3 K) rho*c_p (~2700 kg/m^3 * 1050 J/kgK)
constexpr Cell Up{0, 1, 0};
constexpr Cell Down{0, -1, 0};
constexpr std::array<Cell, 4> Horizontal{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}};

inline Material solidProductOf(Material m) {
    if (m == Material::Magma) return Material::Basalt;
    return material::voxelLithology(m);
}

inline double liquidusOf(Material m) {
    const Material lith = solidProductOf(m);
    const double l = double(material::definitionOf(lith).liquidus);
    return l > 800.0 ? l : 1500.0;
}

inline geometry::Vec3 cellEcefMeters(const geometry::TangentAnchor& anchor, Cell p) {
    const Position c = cellCenter(p);
    const geometry::Vec3 dir = geometry::normalized(anchor.up * anchor.radius + anchor.east * c[0] + anchor.south * c[2]);
    return dir * (anchor.radius + c[1]);
}

// Bingham yield step threshold in 1/16 units (Hulme 1974): hotter fluid lava spreads down to 2/16,
// cooler viscous lava stalls into thick terraced toes (up to 7/16).
int viscousYieldSteps(double kelvin, double solidusK, double liquidusK) {
    const double fluidity = std::clamp((kelvin - solidusK) / std::max(120.0, liquidusK - solidusK), 0.0, 1.0);
    return int(std::round(std::lerp(7.0, 2.0, fluidity)));
}

void markChunkVisualDirty(std::unordered_set<Cell, CellHash>& dirty, Cell cell) {
    const Cell ck = chunkOf(cell);
    dirty.insert(ck);
    const Cell local = cell - ck * ChunkSide;
    if (local.x == 0) dirty.insert(ck - Cell{1, 0, 0});
    if (local.x == ChunkSide - 1) dirty.insert(ck + Cell{1, 0, 0});
    if (local.y == 0) dirty.insert(ck - Cell{0, 1, 0});
    if (local.y == ChunkSide - 1) dirty.insert(ck + Cell{0, 1, 0});
    if (local.z == 0) dirty.insert(ck - Cell{0, 0, 1});
    if (local.z == ChunkSide - 1) dirty.insert(ck + Cell{0, 0, 1});
}

void eraseAwakeAt(ViscousLavaState& state, size_t idx) {
    const Cell c = state.awakeList[idx];
    state.awake.erase(c);
    state.awakeList[idx] = state.awakeList.back();
    state.awakeList.pop_back();
    if (state.cursor > idx) --state.cursor;
}

bool cellDryOpenAir(const Game& game, Cell c) {
    return known(game.world, chunkOf(c)) && materialAt(game.world, c) == Material::Air && waterAt(game.water, c) == 0;
}

// Unbiased deterministic temporal dithering across the 21 K 6-bit thermal quantum so slow cooling
// or warming (|dT| < 10.5 K per 0.125 s step) integrates at the exact physical rate without stalling.
uint8_t advanceThermalCode(uint8_t curCode, double tempK, double dT, double envK, uint64_t stepIndex, Cell p) {
    const double nextK = std::clamp(tempK + dT, envK, 1800.0);
    if (nextK < ThermalMinKelvin + 15.0) return 0;
    uint8_t nextCode = encodeThermal(nextK);
    if (nextCode == curCode && std::abs(dT) > 0.05) {
        constexpr double StepK = (ThermalMaxKelvin - ThermalMinKelvin) / double(ThermalMaxCode - 1);
        const uint64_t period = std::max<uint64_t>(1u, uint64_t(std::llround(StepK / std::abs(dT))));
        const uint64_t cellPhase = uint64_t(uint32_t(p.x)) * 2654435761ULL
                                 ^ uint64_t(uint32_t(p.y)) * 2246822519ULL
                                 ^ uint64_t(uint32_t(p.z)) * 3266489917ULL;
        if (((stepIndex + cellPhase) % period) == 0u) {
            if (dT < 0.0) nextCode = (curCode > 1u) ? uint8_t(curCode - 1u) : 0u;
            else if (curCode < ThermalMaxCode) nextCode = uint8_t(curCode + 1u);
        }
    }
    return nextCode;
}

} // namespace

void wakeLavaCell(ViscousLavaState& state, Cell cell) {
    if (state.awake.size() >= MaxAwakeQueue) return;
    if (state.awake.insert(cell).second) state.awakeList.push_back(cell);
}

void seedChunkLavaThermal(Game& game, Cell chunkKey, bool alreadyMeshed) {
    const auto it = game.world.chunks.find(chunkKey);
    if (it == game.world.chunks.end()) return;
    const TerrainChunk& chunk = it->second;

    bool hasMolten = false;
    for (const TerrainTile& tile : chunk.tiles) {
        if (tile.occupied == 0) continue;
        if (!tile.detail) {
            if (material::voxelIsMolten(tile.uniform)) { hasMolten = true; break; }
        } else {
            for (Material m : *tile.detail) {
                if (material::voxelIsMolten(m)) { hasMolten = true; break; }
            }
            if (hasMolten) break;
        }
    }
    if (!hasMolten) return;

    const Position feet = game.physics.feet();
    const Bounds box = chunkBounds(chunkKey);
    const Position chunkMid{
        (box.min.x + box.max.x) * 0.5 * double(VoxelSize),
        (box.min.y + box.max.y) * 0.5 * double(VoxelSize),
        (box.min.z + box.max.z) * 0.5 * double(VoxelSize),
    };
    const bool nearPlayer = std::hypot(chunkMid[0] - feet[0], chunkMid[2] - feet[2]) <= ActiveRadiusM + ChunkMeters;
    // Worker-premeshed chunks outside the active cellular bubble already carry exact per-voxel thermal faces.
    if (alreadyMeshed && !nearPlayer) return;

    const double bulkK = std::clamp(game.nature.planetSnapshot ? planet::planetMeta(*game.nature.planetSnapshot).surfaceKelvin : 1620.0, 1320.0, 1780.0);
    std::array<double, ChunkSide * ChunkSide> colExposure{};
    colExposure.fill(1.0);
    if (game.nature.planetSnapshot) {
        planet::QueryHint hint{};
        for (int lz = 0; lz < ChunkSide; ++lz) {
            const double cz = (double(box.min.z + lz) + 0.5) * double(VoxelSize);
            for (int lx = 0; lx < ChunkSide; ++lx) {
                const double cx = (double(box.min.x + lx) + 0.5) * double(VoxelSize);
                const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * cx + game.anchor.south * cz);
                colExposure[size_t(lz * ChunkSide + lx)] = planet::samplePlanetTerrain(*game.nature.planetSnapshot, u, &hint).primordialExposure;
            }
        }
    }
    bool touched = false;

    for (int ty = 0; ty < TerrainChunk::TileSide; ++ty) {
        for (int tz = 0; tz < TerrainChunk::TileSide; ++tz) {
            for (int tx = 0; tx < TerrainChunk::TileSide; ++tx) {
                const TerrainTile& tile = chunk.tiles[size_t((ty * TerrainChunk::TileSide + tz) * TerrainChunk::TileSide + tx)];
                if (tile.occupied == 0) continue;
                const Cell tileOrigin = box.min + Cell{tx * VoxelsPerMeter, ty * VoxelsPerMeter, tz * VoxelsPerMeter};
                for (int ly = 0; ly < VoxelsPerMeter; ++ly) {
                    for (int lz = 0; lz < VoxelsPerMeter; ++lz) {
                        for (int lx = 0; lx < VoxelsPerMeter; ++lx) {
                            const Material m = tile.detail
                                ? (*tile.detail)[size_t((ly * VoxelsPerMeter + lz) * VoxelsPerMeter + lx)]
                                : tile.uniform;
                            if (m == Material::Air || m == Material::Water) continue;
                            const Cell p = tileOrigin + Cell{lx, ly, lz};
                            int exposed = 0;
                            bool touchesMolten = false;
                            for (Cell dir : Neighbors) {
                                const Cell nb = p + dir;
                                if (!known(game.world, chunkOf(nb))) continue;
                                const Material nbMat = materialAt(game.world, nb);
                                if (nbMat == Material::Air) ++exposed;
                                else if (material::voxelIsMolten(nbMat)) touchesMolten = true;
                            }
                            if (exposed == 0) continue;
                            const bool molten = material::voxelIsMolten(m);
                            if (!molten && !touchesMolten) continue;
                            if (thermalAt(game.world.thermal, p) == 0) {
                                const geometry::Vec3 ecef = cellEcefMeters(game.anchor, p);
                                const double solidusK = moltenSolidusKelvin(m);
                                const double exp01 = colExposure[size_t((p.z - box.min.z) * ChunkSide + (p.x - box.min.x))];
                                const double initK = molten
                                    ? convectiveLavaKelvin(ecef.x, ecef.y, ecef.z, bulkK, solidusK, double(VoxelSize), exposed, exp01)
                                    : thinCrustOverLavaKelvin(ecef.x, ecef.y, ecef.z, bulkK, solidusK, double(VoxelSize), exposed, exp01);
                                if (const uint8_t code = encodeThermal(initK)) {
                                    setThermal(game.world.thermal, p, code);
                                    touched = true;
                                }
                            }
                            if (molten && nearPlayer) {
                                const Position c = cellCenter(p);
                                if (std::hypot(c[0] - feet[0], c[2] - feet[2]) <= ActiveRadiusM) {
                                    wakeLavaCell(game.viscousLava, p);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if (touched && !alreadyMeshed && !game.dirtyTerrain.contains(chunkKey)) {
        game.view.queue.push_back(chunkKey);
    }
}

void wakeLavaAround(Game& game, Cell center, int radius) {
    const double bulkK = std::clamp(game.nature.planetSnapshot ? planet::planetMeta(*game.nature.planetSnapshot).surfaceKelvin : 1520.0, 1280.0, 1760.0);
    for (int dy = -radius; dy <= radius; ++dy) {
        for (int dz = -radius; dz <= radius; ++dz) {
            for (int dx = -radius; dx <= radius; ++dx) {
                const Cell p = center + Cell{dx, dy, dz};
                if (!known(game.world, chunkOf(p))) continue;
                const Material m = materialAt(game.world, p);
                const SurfaceCover cov = coverAt(game.world.cover, p);
                if (material::voxelIsMolten(m) || (cov.steps > 0 && (material::voxelIsMolten(cov.material) || cov.thermal > 0))
                    || thermalAt(game.world.thermal, p) > 0) {
                    if (material::voxelIsMolten(m) && thermalAt(game.world.thermal, p) == 0) {
                        setThermal(game.world.thermal, p, encodeThermal(bulkK));
                    }
                    wakeLavaCell(game.viscousLava, p);
                }
            }
        }
    }
}

void stepViscousLava(Game& game, double dt, double airKelvin) {
    auto& state = game.viscousLava;
    if (state.awakeList.empty()) return;
    state.accumulator += std::clamp(dt, 0.0, 0.25);
    if (state.accumulator < LavaStepSeconds) return;
    const double stepDt = LavaStepSeconds;
    state.accumulator = std::fmod(state.accumulator, LavaStepSeconds);
    ++state.stepIndex;

    // Round-robin bounded batch selection with O(1) eviction of unloaded or far-away cells so
    // no bucket starves and walking away cleans up automatically.
    const Position feet = game.physics.feet();
    std::vector<Cell> batch;
    batch.reserve(std::min<size_t>(state.awakeList.size(), MaxAwakeCellsPerStep));
    const size_t maxScans = std::min<size_t>(state.awakeList.size(), size_t(MaxAwakeCellsPerStep) * 2);
    for (size_t scanned = 0; scanned < maxScans && int(batch.size()) < MaxAwakeCellsPerStep && !state.awakeList.empty(); ++scanned) {
        if (state.cursor >= state.awakeList.size()) state.cursor = 0;
        const Cell p = state.awakeList[state.cursor];
        const Position c = cellCenter(p);
        if (!known(game.world, chunkOf(p)) || std::hypot(c[0] - feet[0], c[2] - feet[2]) > ActiveRadiusM + 8.0) {
            eraseAwakeAt(state, state.cursor);
            continue;
        }
        batch.push_back(p);
        ++state.cursor;
    }

    const double envK = std::clamp(airKelvin, 200.0, 1850.0);
    std::unordered_set<Cell, CellHash> dirtyChunks;
    std::vector<Cell> changedVoxels;
    std::vector<Cell> sleepList;
    std::vector<Cell> toWake;

    for (const Cell p : batch) {
        if (!known(game.world, chunkOf(p))) {
            sleepList.push_back(p);
            continue;
        }
        const Material mat = materialAt(game.world, p);
        SurfaceCover cov = coverAt(game.world.cover, p);
        const bool hasMoltenCover = cov.steps > 0 && material::voxelIsMolten(cov.material);
        const bool hasThermalCover = cov.steps > 0 && (hasMoltenCover || cov.thermal > 0);
        const bool isMoltenVoxel = material::voxelIsMolten(mat);
        uint8_t voxelCode = thermalAt(game.world.thermal, p);

        if (!isMoltenVoxel && !hasThermalCover && voxelCode == 0) {
            sleepList.push_back(p);
            continue;
        }

        // 1. Update molten or cooling quenched 1/16 surface cover layer sitting on underlying voxel `p`.
        bool coverStillActive = false;
        if (hasThermalCover) {
            const double solidusK = moltenSolidusKelvin(cov.material);
            const double liquidusK = liquidusOf(cov.material);
            double tempK = cov.thermal ? decodeThermal(cov.thermal) : (hasMoltenCover ? solidusK + 180.0 : envK);

            // Radiative + convective cooling scales inversely with slab thickness (Harris et al. 2007;
            // Keszthelyi et al. 2003): thin 1/16 toes chill rapidly into solid volcanic crust.
            const double slabH = std::max(0.024, double(cov.steps) * CoverStepHeight);
            const double radFlux = LavaEmissivity * StefanBoltzmann * (std::pow(tempK, 4.0) - std::pow(envK, 4.0));
            const double convFlux = 18.0 * (tempK - envK);
            double dT = -((radFlux + convFlux) / (LavaHeatCapacity * slabH)) * stepDt;

            // Conduct heat from underlying support `p` (hot molten reservoir below keeps crust glowing).
            const double supportK = voxelCode ? decodeThermal(voxelCode) : (isMoltenVoxel ? liquidusK : envK);
            dT += (supportK - tempK) * 0.22 * stepDt;
            const double nextTempK = std::clamp(tempK + dT, envK, 1800.0);
            const uint8_t nextCoverCode = advanceThermalCode(cov.thermal, tempK, dT, envK, state.stepIndex, p);
            tempK = nextTempK;

            // Viscous 1/16 Bingham slumping into lowest adjacent open dry neighbor (Hulme 1974).
            bool flowed = false;
            if (hasMoltenCover && tempK >= solidusK && cov.steps >= 2) {
                const int yieldSteps = viscousYieldSteps(tempK, solidusK, liquidusK);
                Cell bestTarget{};
                int bestDrop = yieldSteps - 1;
                const int myLevel = p.y * CoverSteps + int(cov.steps);
                for (const Cell side : Horizontal) {
                    const Cell nb = p + side;
                    if (!known(game.world, chunkOf(nb))) continue;
                    const Material nbMat = materialAt(game.world, nb);
                    Cell dst{};
                    int dstLevel = myLevel;
                    if (nbMat == Material::Air) {
                        if (waterAt(game.water, nb) > 0) continue;
                        const Cell below = nb + Down;
                        if (!known(game.world, chunkOf(below))) continue;
                        const Material belowMat = materialAt(game.world, below);
                        if (!coverSupportedBy(belowMat, cov.material)) continue;
                        const SurfaceCover belowCov = coverAt(game.world.cover, below);
                        if (belowCov.steps && !material::voxelIsMolten(belowCov.material)) continue;
                        dst = below;
                        dstLevel = below.y * CoverSteps + int(belowCov.steps);
                    } else if (coverSupportedBy(nbMat, cov.material) && cellDryOpenAir(game, nb + Up)) {
                        const SurfaceCover nbCov = coverAt(game.world.cover, nb);
                        if (nbCov.steps && !material::voxelIsMolten(nbCov.material)) continue;
                        dst = nb;
                        dstLevel = nb.y * CoverSteps + int(nbCov.steps);
                    } else {
                        continue;
                    }
                    const int drop = myLevel - dstLevel;
                    if (drop > bestDrop) {
                        bestDrop = drop;
                        bestTarget = dst;
                        flowed = true;
                    }
                }
                if (flowed) {
                    const int moveSteps = std::min<int>(cov.steps, std::clamp((bestDrop - yieldSteps + 2) / 2, 1, 2));
                    const SurfaceCover dstCov = coverAt(game.world.cover, bestTarget);
                    const int total = int(dstCov.steps) + moveSteps;
                    const double dstK = dstCov.steps && dstCov.thermal ? decodeThermal(dstCov.thermal) : tempK;
                    const double mixK = (dstCov.steps * dstK + moveSteps * tempK) / double(std::max(1, total));
                    const uint8_t mixCode = encodeThermal(mixK);
                    if (total >= CoverSteps) {
                        const Cell promoted = bestTarget + Up;
                        if (cellDryOpenAir(game, promoted)) {
                            setCover(game.world.cover, bestTarget, {});
                            setVoxel(game.world, promoted, cov.material);
                            setThermal(game.world.thermal, promoted, mixCode);
                            changedVoxels.push_back(promoted);
                            const int rem = total - CoverSteps;
                            if (rem > 0 && cellDryOpenAir(game, promoted + Up)) {
                                setCover(game.world.cover, promoted, {cov.material, uint8_t(rem), mixCode});
                            }
                            toWake.push_back(promoted);
                            markChunkVisualDirty(dirtyChunks, bestTarget);
                            markChunkVisualDirty(dirtyChunks, promoted);
                            cov.steps = uint8_t(int(cov.steps) - moveSteps);
                        } else {
                            flowed = false;
                        }
                    } else {
                        setCover(game.world.cover, bestTarget, {cov.material, uint8_t(total), mixCode});
                        toWake.push_back(bestTarget);
                        markChunkVisualDirty(dirtyChunks, bestTarget);
                        cov.steps = uint8_t(int(cov.steps) - moveSteps);
                    }
                }
            }

            if (cov.steps == 0) {
                setCover(game.world.cover, p, {});
                markChunkVisualDirty(dirtyChunks, p);
            } else {
                const Material nextMat = (hasMoltenCover && tempK < solidusK - 40.0) ? solidProductOf(cov.material) : cov.material;
                const uint8_t nextCode = nextCoverCode;
                if (nextMat != cov.material || nextCode != cov.thermal || flowed) {
                    cov.material = nextMat;
                    cov.thermal = nextCode;
                    setCover(game.world.cover, p, cov);
                    markChunkVisualDirty(dirtyChunks, p);
                }
                coverStillActive = material::voxelIsMolten(cov.material) || cov.thermal > 0;
            }
        }

        // 2. Update full molten or cooling solid voxel thermal state at `p`.
        bool voxelStillActive = false;
        if (isMoltenVoxel || voxelCode > 0) {
            const double solidusK = moltenSolidusKelvin(mat);
            const double liquidusK = liquidusOf(mat);
            double tempK = voxelCode ? decodeThermal(voxelCode) : (isMoltenVoxel ? liquidusK : envK);

            int exposedAir = 0;
            double nbSumK = 0.0;
            double nbWeight = 0.0;
            bool hasHotNeighbor = false;
            for (const Cell dir : Neighbors) {
                const Cell nb = p + dir;
                if (!known(game.world, chunkOf(nb))) continue;
                const Material nbMat = materialAt(game.world, nb);
                if (nbMat == Material::Air) {
                    ++exposedAir;
                } else {
                    const uint8_t nbCode = thermalAt(game.world.thermal, nb);
                    const bool nbMolten = material::voxelIsMolten(nbMat);
                    const double nbK = nbCode ? decodeThermal(nbCode) : (nbMolten ? liquidusOf(nbMat) : envK);
                    const double weight = (dir == Down && nbMolten) ? 2.4 : 1.0;
                    nbSumK += nbK * weight;
                    nbWeight += weight;
                    if (nbMolten || nbCode > 2) hasHotNeighbor = true;
                }
            }

            double dT = 0.0;
            if (exposedAir > 0) {
                const double radFlux = LavaEmissivity * StefanBoltzmann * (std::pow(tempK, 4.0) - std::pow(envK, 4.0));
                const double convFlux = 14.0 * (tempK - envK);
                dT -= ((radFlux + convFlux) * double(exposedAir) / (LavaHeatCapacity * double(VoxelSize) * 1.8)) * stepDt;
            }
            if (nbWeight > 0.0) {
                const double meanNbK = nbSumK / nbWeight;
                dT += (meanNbK - tempK) * 0.16 * stepDt;
            }
            const uint8_t nextCode = advanceThermalCode(voxelCode, tempK, dT, envK, state.stepIndex, p);
            tempK = std::clamp(tempK + dT, envK, 1800.0);

            bool solidified = false;
            if (isMoltenVoxel && exposedAir > 0 && tempK < solidusK - 55.0 && envK < solidusK - 100.0) {
                // Quench into solid walkable volcanic rock while retaining residual glowing thermal code.
                setVoxel(game.world, p, solidProductOf(mat));
                setThermal(game.world.thermal, p, nextCode);
                changedVoxels.push_back(p);
                markChunkVisualDirty(dirtyChunks, p);
                solidified = true;
            } else if (nextCode != voxelCode) {
                setThermal(game.world.thermal, p, nextCode);
                markChunkVisualDirty(dirtyChunks, p);
            }

            // Viscous 1/16 ooze from exposed molten top voxel onto a lower dry neighbor (strict volume conservation).
            const Cell supportBelow = p + Down;
            if (isMoltenVoxel && !solidified && tempK >= solidusK && cellDryOpenAir(game, p + Up)
                && coverAt(game.world.cover, p).steps == 0 && known(game.world, chunkOf(supportBelow))) {
                const Material belowMat = materialAt(game.world, supportBelow);
                if (coverSupportedBy(belowMat, mat)) {
                    const int yieldSteps = viscousYieldSteps(tempK, solidusK, liquidusK);
                    const int myLevel = p.y * CoverSteps;
                    Cell bestDst{};
                    int bestDrop = yieldSteps - 1;
                    bool canOoze = false;
                    for (const Cell side : Horizontal) {
                        const Cell nb = p + side;
                        if (!cellDryOpenAir(game, nb)) continue;
                        const Cell nbBelow = nb + Down;
                        if (!known(game.world, chunkOf(nbBelow))) continue;
                        const Material nbBelowMat = materialAt(game.world, nbBelow);
                        if (!coverSupportedBy(nbBelowMat, mat)) continue;
                        const SurfaceCover nbCov = coverAt(game.world.cover, nbBelow);
                        if (nbCov.steps && !material::voxelIsMolten(nbCov.material)) continue;
                        const int drop = (myLevel + CoverSteps) - (nbBelow.y * CoverSteps + int(nbCov.steps));
                        if (drop > bestDrop) {
                            bestDrop = drop;
                            bestDst = nbBelow;
                            canOoze = true;
                        }
                    }
                    if (canOoze) {
                        const int moveSteps = 2;
                        const SurfaceCover dstCov = coverAt(game.world.cover, bestDst);
                        const int dstTotal = int(dstCov.steps) + moveSteps;
                        const uint8_t code = encodeThermal(tempK);
                        const Cell promoted = bestDst + Up;
                        if (dstTotal < CoverSteps || cellDryOpenAir(game, promoted)) {
                            // Demote source full voxel to (16 - moveSteps)/16 molten cover on `p + Down`.
                            setVoxel(game.world, p, Material::Air);
                            changedVoxels.push_back(p);
                            setCover(game.world.cover, supportBelow, {mat, uint8_t(CoverSteps - moveSteps), code});
                            toWake.push_back(supportBelow);
                            markChunkVisualDirty(dirtyChunks, p);
                            markChunkVisualDirty(dirtyChunks, supportBelow);
                            if (dstTotal >= CoverSteps) {
                                setCover(game.world.cover, bestDst, {});
                                setVoxel(game.world, promoted, mat);
                                setThermal(game.world.thermal, promoted, code);
                                changedVoxels.push_back(promoted);
                                if (dstTotal > CoverSteps && cellDryOpenAir(game, promoted + Up)) {
                                    setCover(game.world.cover, promoted, {mat, uint8_t(dstTotal - CoverSteps), code});
                                }
                                toWake.push_back(promoted);
                                markChunkVisualDirty(dirtyChunks, bestDst);
                                markChunkVisualDirty(dirtyChunks, promoted);
                            } else {
                                setCover(game.world.cover, bestDst, {mat, uint8_t(dstTotal), code});
                                toWake.push_back(bestDst);
                                markChunkVisualDirty(dirtyChunks, bestDst);
                            }
                        }
                    }
                }
            }
            voxelStillActive = (isMoltenVoxel && !solidified) || nextCode > 0 || hasHotNeighbor;
        }

        if (!coverStillActive && !voxelStillActive) {
            sleepList.push_back(p);
        }
    }

    if (!sleepList.empty()) {
        std::unordered_set<Cell, CellHash> sleeping(sleepList.begin(), sleepList.end());
        for (size_t i = 0; i < state.awakeList.size(); ) {
            if (sleeping.contains(state.awakeList[i])) eraseAwakeAt(state, i);
            else ++i;
        }
    }
    for (const Cell c : toWake) wakeLavaCell(state, c);
    if (!changedVoxels.empty()) markTerrainChanged(game, changedVoxels);
    for (const Cell ck : dirtyChunks) {
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
            game.view.queue.push_back(ck);
        }
    }
}

} // namespace derivean
