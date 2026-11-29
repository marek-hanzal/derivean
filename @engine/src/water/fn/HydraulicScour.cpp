#include "water/fn/HydraulicScour.hpp"

#include "voxel/constant/Materials.hpp"
#include "water/type/WaterTransfer.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <queue>
#include <unordered_set>

namespace derivean {
namespace {

constexpr int MaxBreachCells = 512;
constexpr size_t MaxBfsVisited = 768;
constexpr int MaxBfsReach = 6;
constexpr size_t MaxAwakeChecked = 96;
constexpr size_t MaxErodedPerStep = 8;
constexpr size_t MaxScourEntries = 2048;

Cell cellOfIndex(Cell tile, int i) {
    return tile * VoxelsPerMeter
         + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), (i / VoxelsPerMeter) % VoxelsPerMeter};
}

bool brickKeyLess(Cell a, Cell b) {
    if (a.y != b.y) return a.y < b.y;
    if (a.z != b.z) return a.z < b.z;
    return a.x < b.x;
}

struct ColWaterInfo {
    double ground{};
    double waterY{-1e9};
    bool hasWater{};
    bool isMarine{};
};

} // namespace

bool isErodibleBank(Material m) {
    return m != Material::Air && materialInfo(m).matter == Matter::Granular;
}

float bankErodibility(Material m) {
    if (!isErodibleBank(m)) return 0.0f;
    switch (m) {
        case Material::Sand:
        case Material::Silt:
        case Material::Snow:
            return 1.50f;
        case Material::Regolith:
            return 1.15f;
        case Material::Gravel:
        case Material::Scree:
        case Material::Till:
            return 0.85f;
        default:
            return 1.00f;
    }
}

uint64_t coupleEditToWater(WaterState& water, const VoxelWorld& world,
                           const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor,
                           double tideHeight, std::span<const Cell> changed) {
    if (changed.empty() || planet.surfaceWater <= 0.0) return 0;

    Cell bMin = changed.front();
    Cell bMax = changed.front();
    for (Cell c : changed) {
        bMin.x = std::min(bMin.x, c.x);
        bMin.y = std::min(bMin.y, c.y);
        bMin.z = std::min(bMin.z, c.z);
        bMax.x = std::max(bMax.x, c.x);
        bMax.y = std::max(bMax.y, c.y);
        bMax.z = std::max(bMax.z, c.z);
    }

    // Bounded 3D air-connected BFS from the directly excavated cells (unloaded chunks are solid, never air).
    std::unordered_set<Cell, CellHash> visited;
    visited.reserve(MaxBfsVisited);
    std::vector<Cell> connectedAir;
    connectedAir.reserve(MaxBfsVisited);
    std::queue<Cell> q;

    for (Cell c : changed) {
        if (!known(world, chunkOf(c)) || materialAt(world, c) != Material::Air) continue;
        if (visited.insert(c).second) q.push(c);
    }
    if (q.empty()) return 0;

    std::unordered_map<Cell, ColWaterInfo, CellHash> colCache;
    int32_t hint = -1;
    auto queryColumn = [&](int cx, int cz) -> const ColWaterInfo& {
        const Cell key{cx, 0, cz};
        if (auto it = colCache.find(key); it != colCache.end()) return it->second;
        const double wx = (double(cx) + 0.5) * double(VoxelSize);
        const double wz = (double(cz) + 0.5) * double(VoxelSize);
        const sim::Vec3 u = sim::normalized(anchor.up * anchor.radius + anchor.east * wx + anchor.south * wz);
        const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(planet, u, &hint);

        ColWaterInfo info{};
        info.ground = col.ground;
        if (col.freshwaterLevel > col.ground + 0.08) {
            info.waterY = col.freshwaterLevel;
            info.isMarine = col.marinePool;
            info.hasWater = true;
        }
        if (col.oceanConnected && col.seaLevel > -50000.0) {
            const double seaSurf = col.seaLevel + tideHeight;
            if (seaSurf > col.ground + 0.08 && (!info.hasWater || seaSurf > info.waterY)) {
                info.waterY = seaSurf;
                info.isMarine = true;
                info.hasWater = true;
            }
        }
        return colCache.emplace(key, info).first->second;
    };

    auto openToWaterSurface = [&](Cell c, double waterY) {
        const int topY = int(std::ceil(waterY / double(VoxelSize))) + 1;
        for (int y = c.y + 1; y <= topY; ++y) {
            const Cell up{c.x, y, c.z};
            if (!known(world, chunkOf(up)) || materialAt(world, up) != Material::Air) return false;
        }
        return true;
    };

    bool foundOpenSource = false;
    bool isMarine = false;
    double bestWaterY = -1e9;

    const Bounds searchLimit{
        {bMin.x - MaxBfsReach, bMin.y - 2, bMin.z - MaxBfsReach},
        {bMax.x + MaxBfsReach + 1, bMax.y + MaxBfsReach + 1, bMax.z + MaxBfsReach + 1},
    };

    while (!q.empty() && connectedAir.size() < MaxBfsVisited) {
        const Cell cur = q.front();
        q.pop();
        connectedAir.push_back(cur);

        const ColWaterInfo& col = queryColumn(cur.x, cur.z);
        const double curBottom = double(cur.y) * double(VoxelSize);
        if (col.hasWater && col.waterY > curBottom + 1e-4 && col.waterY > bestWaterY
            && curBottom >= col.ground - 1.5 && openToWaterSurface(cur, col.waterY)) {
            bestWaterY = col.waterY;
            isMarine = col.isMarine;
            foundOpenSource = true;
        }

        for (Cell d : Neighbors) {
            const Cell nb = cur + d;
            if (!searchLimit.contains(nb) || visited.contains(nb)) continue;
            if (!known(world, chunkOf(nb)) || materialAt(world, nb) != Material::Air) continue;
            visited.insert(nb);
            q.push(nb);
        }
    }

    if (!foundOpenSource) return 0;

    uint64_t injected = 0;
    int filledCells = 0;
    for (Cell point : connectedAir) {
        if (filledCells >= MaxBreachCells) break;
        const double cellBottom = double(point.y) * double(VoxelSize);
        if (cellBottom >= bestWaterY - 1e-4) continue;
        const double submerge = std::clamp((bestWaterY - cellBottom) / double(VoxelSize), 0.0, 1.0);
        const int targetFill = int(std::lround(submerge * double(WaterUnits)));
        if (targetFill <= 0) continue;
        const int existing = waterAt(water, point);
        if (existing >= targetFill) continue;
        const int delta = targetFill - existing;
        addWater(water, point, delta);
        injected += uint64_t(delta);
        ++filledCells;
    }

    if (injected > 0) {
        if (isMarine) water.budget.oceanInflow += injected;
        else water.budget.freshwaterInflow += injected;
        wakeWater(water, changed);
    }
    return injected;
}

size_t stepHydraulicScour(WaterState& water, VoxelWorld& world, SandState& sand,
                          HydroBreachState& hydro, double dt, std::vector<Cell>& eroded) {
    if (dt <= 0.0 || water.bricks.empty()) return 0;

    // Collect wet bricks that have at least one awake cell and sort deterministically so round-robin
    // cursor rotation prevents hash-order non-determinism and multi-breach starvation.
    std::vector<Cell> activeTiles;
    activeTiles.reserve(water.bricks.size());
    for (const auto& [tile, brick] : water.bricks) {
        if (!brick.wet) continue;
        bool hasAwake = false;
        for (uint64_t word : brick.awake) {
            if (word != 0) { hasAwake = true; break; }
        }
        if (hasAwake) activeTiles.push_back(tile);
    }
    if (activeTiles.empty()) return 0;
    std::sort(activeTiles.begin(), activeTiles.end(), brickKeyLess);

    const size_t startTile = size_t(hydro.scourCursor % uint64_t(activeTiles.size()));
    const size_t beforeCount = eroded.size();
    size_t checked = 0;
    size_t tilesVisited = 0;
    static constexpr Cell FlowDirs[5] = {{0, -1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}};
    static constexpr Cell SideDirs[4] = {{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}};

    for (size_t k = 0; k < activeTiles.size() && checked < MaxAwakeChecked; ++k) {
        const Cell tile = activeTiles[(startTile + k) % activeTiles.size()];
        ++tilesVisited;
        const auto it = water.bricks.find(tile);
        if (it == water.bricks.end() || !it->second.wet) continue;
        const WaterBrick& brick = it->second;

        for (size_t w = 0; w < brick.awake.size(); ++w) {
            uint64_t mask = brick.awake[w];
            while (mask != 0) {
                const int bit = std::countr_zero(mask);
                mask &= mask - 1;
                if (++checked > MaxAwakeChecked) goto done;

                const int idx = int(w * 64) + bit;
                const int fill = int(brick.amount[size_t(idx)]);
                if (fill < WaterUnits / 4) continue;

                const Cell wCell = cellOfIndex(tile, idx);

                // Require an active hydraulic gradient (rushing / falling water, not a still level pond).
                double flowX = 0.0, flowZ = 0.0;
                bool hasGradient = false;
                for (Cell d : FlowDirs) {
                    const Cell nb = wCell + d;
                    if (materialAt(world, nb) != Material::Air) continue;
                    const int nbFill = waterAt(water, nb);
                    if (d.y < 0 && nbFill < WaterUnits) {
                        hasGradient = true;
                    } else if (d.y == 0 && nbFill + WaterUnits / 4 < fill) {
                        hasGradient = true;
                        flowX += double(d.x);
                        flowZ += double(d.z);
                    }
                }
                if (!hasGradient) continue;

                const double flowLen = std::hypot(flowX, flowZ);
                if (flowLen > 1e-4) { flowX /= flowLen; flowZ /= flowLen; }

                const float fillFrac = float(fill) / float(WaterUnits);
                for (Cell d : FlowDirs) {
                    const Cell nb = wCell + d;
                    if (!known(world, chunkOf(nb))) continue;
                    const Material mat = materialAt(world, nb);
                    if (!isErodibleBank(mat)) continue;

                    // Prevent flat-bed scour/redeposit loops: only scour a bed voxel beneath water if it has
                    // a lower or horizontal air exit (notch lip / cascade edge) where the grain can wash out.
                    if (d.y < 0) {
                        bool hasExit = (materialAt(world, nb + Cell{0, -1, 0}) == Material::Air);
                        for (Cell s : SideDirs) {
                            if (materialAt(world, nb + s) == Material::Air) { hasExit = true; break; }
                        }
                        if (!hasExit) continue;
                    }

                    float& work = hydro.scourWork[nb];
                    work += float(dt) * bankErodibility(mat) * fillFrac;
                    if (work >= 1.0f) {
                        hydro.scourWork.erase(nb);
                        setVoxel(world, nb, Material::Air);
                        // Spawn inside the open rushing water cell moving downstream so the grain washes away cleanly.
                        const Position grainPos{
                            (wCell.x + 0.5) * double(VoxelSize),
                            (wCell.y + 0.5) * double(VoxelSize),
                            (wCell.z + 0.5) * double(VoxelSize),
                        };
                        sand.grains.push_back({grainPos, {flowX * 1.15, 0.45, flowZ * 1.15}, mat});
                        eroded.push_back(nb);
                        if (eroded.size() - beforeCount >= MaxErodedPerStep) goto done;
                    }
                }
            }
        }
    }

done:
    hydro.scourCursor += std::max<uint64_t>(1, uint64_t(tilesVisited));

    if (hydro.scourWork.size() > MaxScourEntries) {
        std::erase_if(hydro.scourWork, [&](const auto& entry) {
            return !isErodibleBank(materialAt(world, entry.first));
        });
        if (hydro.scourWork.size() > MaxScourEntries) {
            // Evict only the lowest-progress entries instead of wiping high-progress breach work.
            std::vector<std::pair<float, Cell>> ranked;
            ranked.reserve(hydro.scourWork.size());
            for (const auto& [cell, work] : hydro.scourWork) ranked.emplace_back(work, cell);
            const size_t evictCount = hydro.scourWork.size() - (MaxScourEntries * 3) / 4;
            std::nth_element(ranked.begin(), ranked.begin() + ptrdiff_t(evictCount), ranked.end(),
                             [](const auto& a, const auto& b) { return a.first < b.first; });
            for (size_t i = 0; i < evictCount; ++i) hydro.scourWork.erase(ranked[i].second);
        }
    }
    return eroded.size() - beforeCount;
}

} // namespace derivean
