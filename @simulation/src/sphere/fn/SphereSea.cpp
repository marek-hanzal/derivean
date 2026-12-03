// Initial and aggregate-only marine fill (440 lines). It uses shared diagnostic publication.
#include "sphere/fn/SpherePlanet.hpp"

#include "sphere/fn/SphereMarine.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>

namespace derivean::sim {
namespace {

using HeapNode = std::pair<double, int32_t>;

struct MarineFill {
    double level;
    size_t wetEnd;
    double overflowExcess{};
    size_t overflowEnd{};
};

template<class Heights>
MarineFill fillMarine(const grid::IcoGrid& grid, const std::vector<HeapNode>& order,
                      const Heights& floor, double water) {
    if (water <= 0.0) return {order.front().first, 0};
    double area = 0.0, weighted = 0.0;
    for (size_t i = 0; i < order.size();) {
        const double spill = order[i].first;
        const double oldVolume = area * spill - weighted;
        size_t end = i;
        while (end < order.size() && order[end].first <= spill + 1e-9) {
            const size_t c = size_t(order[end++].second);
            area += grid.area[c];
            weighted += grid.area[c] * floor[c];
        }
        const double next = end < order.size() ? order[end].first : std::numeric_limits<double>::infinity();
        if (area * next - weighted >= water) {
            const double stage = (water + weighted) / area;
            if (stage > spill) return {stage, end};
            // The supplier stays at the sill as overflow fills its receiving depression.
            return {spill, i, std::max(0.0, water - oldVolume), end};
        }
        i = end;
    }
    return {(water + weighted) / area, order.size()};
}

template<class Heights>
std::vector<HeapNode> spillFrom(const grid::IcoGrid& grid, const Heights& floor, const std::vector<int32_t>& seeds) {
    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> queue;
    std::vector<uint8_t> queued(size_t(grid.cells), 0);
    std::vector<HeapNode> order;
    order.reserve(size_t(grid.cells));
    for (int32_t seed : seeds) {
        queued[size_t(seed)] = 1;
        queue.push({double(floor[size_t(seed)]), seed});
    }
    while (!queue.empty()) {
        const auto [spill, cell] = queue.top();
        queue.pop();
        order.emplace_back(spill, cell);
        const size_t c = size_t(cell);
        for (uint8_t i = 0; i < grid.degree[c]; ++i) {
            const size_t next = size_t(grid.neighbors[c][i]);
            if (queued[next]) continue;
            queued[next] = 1;
            queue.push({std::max(spill, double(floor[next])), int32_t(next)});
        }
    }
    return order;
}

} // namespace

void solveSphereSeaLevel(planet::Planet& planet, bool calculateTides) {
    if (!planet.ocean.marineCellM3.empty()) {
        settleSphereStandingWater(planet, calculateTides);
        return;
    }

    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    planet.hydrology.freshwaterVolume = 0.0;
    planet.ocean.oceanWet.assign(n, 0);
    planet.ocean.oceanMask.assign(n, 0.0f);
    planet.ocean.seaLevel = ocean::DryWaterLevel;
    planet.ocean.tideMoments = {};
    if (planet.ocean.surfaceWater <= 0.0 || n == 0) {
        std::fill(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(), ocean::DryWaterLevel);
        std::fill(planet.hydrology.freshwaterCellM3.begin(), planet.hydrology.freshwaterCellM3.end(), 0.0);
        return;
    }

    const bool hasStock = planet.hydrology.freshwaterCellM3.size() == n;
    if (hasStock && planet.hydrology.freshwaterLevel.empty()) planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    const bool hasFresh = planet.hydrology.freshwaterLevel.size() == n;
    // Priority-Flood reference: docs/credits/landscape.md.
    std::vector<int32_t> seeds;
    std::vector<uint8_t> isSeed(n, 0);
    int32_t deepest = 0;
    // The first ocean collects in the primordial basin and reaches adjacent
    // basins over their sills. A basalt cell does not supply a separate ocean
    // just because it has not developed continental material yet.
    const bool fromFormation = !planet.crust.primordialMafic.empty();
    for (size_t c = 0; c < n; ++c) {
        if (planet.topography.elevation[c] < planet.topography.elevation[size_t(deepest)]) deepest = int32_t(c);
        if (!fromFormation && planet.crust.felsic[c] / grid.area[c] < 9000.0) seeds.push_back(int32_t(c));
    }
    if (seeds.empty()) seeds.push_back(planet.ocean.marineSourceCell >= 0 ? planet.ocean.marineSourceCell : deepest);
    for (int32_t seed : seeds) isSeed[size_t(seed)] = 1;
    const auto dryOrder = spillFrom(grid, planet.topography.elevation, seeds);

    std::vector<double> baseFloor(planet.topography.elevation.begin(), planet.topography.elevation.end());
    const auto freshAt = [&](size_t cell) {
        if (hasStock) return planet.hydrology.freshwaterCellM3[cell];
        return std::max(0.0, planet.hydrology.freshwaterLevel[cell] - planet.topography.elevation[cell]) * grid.area[cell];
    };
    const auto storeFresh = [&](size_t cell, double volume, double level) {
        if (hasStock) planet.hydrology.freshwaterCellM3[cell] = volume;
        baseFloor[cell] = volume > 0.0 ? level : planet.topography.elevation[cell];
        planet.hydrology.freshwaterLevel[cell] = volume > 0.0 ? baseFloor[cell] : ocean::DryWaterLevel;
    };
    double reserved = 0.0;
    if (hasFresh) {
        for (size_t c = 0; c < n; ++c) {
            const double stored = freshAt(c);
            const double bed = planet.topography.elevation[c];
            double level = planet.hydrology.freshwaterLevel[c];
            if (hasStock) {
                const double projected = bed + stored / grid.area[c];
                // Keep the common head of a settled terrace within floating-point
                // reconstruction error. The liquid stock still owns its volume.
                const double scale = std::max({1.0, std::abs(bed), std::abs(projected)});
                if (std::abs(level - projected) > 4.0 * std::numeric_limits<double>::epsilon() * scale)
                    level = projected;
            }
            storeFresh(c, stored, level);
            reserved += stored;
        }
    }
    if (reserved > planet.ocean.surfaceWater) {
        // Lower all stages by the same amount so a level lake stays level, even
        // when its floor varies and the shallower cells dry first.
        std::vector<std::pair<double, double>> depths;
        for (size_t c = 0; c < n; ++c)
            if (baseFloor[c] > planet.topography.elevation[c])
                depths.emplace_back(baseFloor[c] - planet.topography.elevation[c], grid.area[c]);
        std::sort(depths.begin(), depths.end(), std::greater<>{});
        double area = 0.0, volume = 0.0, drawdown = 0.0;
        for (const auto& [depth, cellArea] : depths) {
            if (depth <= drawdown) break;
            area += cellArea;
            volume += depth * cellArea;
            drawdown = std::max(0.0, (volume - planet.ocean.surfaceWater) / area);
        }
        reserved = 0.0;
        for (size_t c = 0; c < n; ++c) {
            const double cellVolume = std::max(0.0, freshAt(c) - drawdown * grid.area[c]);
            const double held = std::min(cellVolume, planet.ocean.surfaceWater - reserved);
            storeFresh(c, held, std::max(double(planet.topography.elevation[c]), baseFloor[c] - drawdown));
            reserved += held;
        }
    }

    size_t outletCount = 0;
    const auto drainLakes = [&] {
        // Drainage needs an actual receiving basin. An eligible but dry crust
        // seed cannot drain a lake through a ridge.
        while (reserved < planet.ocean.surfaceWater) {
            const double provisionalHead = fillMarine(grid, dryOrder, planet.topography.elevation,
                                                       planet.ocean.surfaceWater - reserved).level;
            std::vector<int32_t> wetSeeds;
            for (int32_t seed : seeds)
                if (baseFloor[size_t(seed)] < provisionalHead) wetSeeds.push_back(seed);
            if (wetSeeds.size() == outletCount) break;
            outletCount = wetSeeds.size();

            // Releasing water can activate another receiving seed. The marine
            // stock only grows here, so each repeat adds at least one outlet.
            std::vector<HeapNode> activeSpills;
            if (wetSeeds.size() != seeds.size()) activeSpills = spillFrom(grid, planet.topography.elevation, wetSeeds);
            const auto& outlets = activeSpills.empty() ? dryOrder : activeSpills;
            reserved = 0.0;
            for (const auto& [spill, cell] : outlets) {
                const size_t c = size_t(cell);
                const double bed = planet.topography.elevation[c];
                double volume = freshAt(c);
                if (baseFloor[c] > spill) {
                    volume = std::min(volume, (spill - bed) * grid.area[c]);
                    storeFresh(c, volume, spill);
                }
                reserved += volume;
            }
        }
    };

    std::vector<HeapNode> effectiveOrder;
    MarineFill fill{};
    if (reserved >= planet.ocean.surfaceWater) {
        planet.hydrology.freshwaterVolume = reserved;
        return;
    }
    for (;;) {
        if (reserved > 0.0) drainLakes();

        // Preserve disconnected lake storage when a dry marine seed would
        // otherwise become eligible below its current freshwater stage.
        if (std::any_of(dryOrder.begin(), dryOrder.end(),
                        [&](const HeapNode& entry) { return baseFloor[size_t(entry.second)] > entry.first; }))
            effectiveOrder = spillFrom(grid, baseFloor, seeds);
        else
            effectiveOrder.clear();
        const auto& order = effectiveOrder.empty() ? dryOrder : effectiveOrder;
        fill = fillMarine(grid, order, baseFloor, planet.ocean.surfaceWater - reserved);
        if (reserved <= 0.0) break;

        // Once a sill is submerged, its lake loses its separate reserve.
        // The new marine stock can now reach further outlets in this solve.
        bool merged = false;
        for (size_t k = 0; k < fill.wetEnd; ++k) {
            const size_t c = size_t(order[k].second);
            const double bed = planet.topography.elevation[c];
            if (baseFloor[c] <= bed || bed >= fill.level) continue;
            storeFresh(c, 0.0, bed);
            merged = true;
        }
        if (!merged) break;
        reserved = 0.0;
        for (size_t c = 0; c < n; ++c) reserved += freshAt(c);
    }
    planet.hydrology.freshwaterVolume = reserved;
    const auto& spillOrder = effectiveOrder.empty() ? dryOrder : effectiveOrder;
    const auto [level, wetEnd, overflowExcess, overflowEnd] = fill;
    planet.ocean.seaLevel = level;

    for (size_t k = 0; k < wetEnd; ++k) {
        const size_t c = size_t(spillOrder[k].second);
        if (planet.topography.elevation[c] < level) planet.ocean.oceanWet[c] = 1;
    }

    if (wetEnd < overflowEnd) {
        std::vector<uint8_t> inGroup(n, 0);
        for (size_t k = wetEnd; k < overflowEnd; ++k) {
            const size_t c = size_t(spillOrder[k].second);
            inGroup[c] = 1;
        }

        if (overflowExcess > 1e-9) {
            auto writeOverflow = [&](int32_t c, double targetLevel) {
                const size_t ci = size_t(c);
                if (baseFloor[ci] >= targetLevel - 1e-9) return;
                if (planet.ocean.marinePoolLevel[ci] == ocean::DryWaterLevel || targetLevel > planet.ocean.marinePoolLevel[ci]) {
                    planet.ocean.marinePoolLevel[ci] = targetLevel;
                }
            };

            // Scoped recursive Priority-Flood: each recursion level owns its own `sillQueue` & `sillVisited`
            // at `capLevel` and drains the entire connected frontier of `capLevel` sills simultaneously so
            // multi-branch Y-forks fill symmetrically regardless of neighbor order (DREV-015).
            std::vector<uint8_t> filled(n, 0);
            auto spillIntoGroup = [&](auto&& self, double vol, double capLevel,
                                      const std::vector<uint8_t>& groupMask,
                                      std::vector<int32_t> sillQueue) -> double {
                std::vector<uint8_t> sillVisited(n, 0);
                for (int32_t s : sillQueue) sillVisited[size_t(s)] = 1;
                double rem = vol;
                size_t sillHead = 0;

                while (rem > 1e-9 && sillHead < sillQueue.size()) {
                    std::vector<int32_t> basinSeeds;
                    std::vector<uint8_t> seedSeen(n, 0);
                    while (sillHead < sillQueue.size()) {
                        const int32_t sc = sillQueue[sillHead++];
                        if (baseFloor[size_t(sc)] < capLevel - 1e-9) {
                            if (!filled[size_t(sc)] && !seedSeen[size_t(sc)]) {
                                seedSeen[size_t(sc)] = 1;
                                basinSeeds.push_back(sc);
                            }
                            continue;
                        }
                        const uint8_t deg = grid.degree[size_t(sc)];
                        for (uint8_t d = 0; d < deg; ++d) {
                            const int32_t nb = grid.neighbors[size_t(sc)][d];
                            if (!groupMask[size_t(nb)]) continue;
                            if (baseFloor[size_t(nb)] < capLevel - 1e-9) {
                                if (!filled[size_t(nb)] && !seedSeen[size_t(nb)]) {
                                    seedSeen[size_t(nb)] = 1;
                                    basinSeeds.push_back(nb);
                                }
                            } else if (!sillVisited[size_t(nb)] && baseFloor[size_t(nb)] <= capLevel + 1e-9) {
                                sillVisited[size_t(nb)] = 1;
                                sillQueue.push_back(nb);
                            }
                        }
                    }
                    if (basinSeeds.empty()) break;

                    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> lpq;
                    std::vector<uint8_t> lQueued(n, 0);
                    for (int32_t s : basinSeeds) {
                        if (filled[size_t(s)] || lQueued[size_t(s)]) continue;
                        lQueued[size_t(s)] = 1;
                        lpq.push({baseFloor[size_t(s)], s});
                    }
                    if (lpq.empty()) continue;

                    std::vector<HeapNode> localOrder;
                    while (!lpq.empty()) {
                        const auto [lh, cur] = lpq.top();
                        lpq.pop();
                        if (lh >= capLevel - 1e-9) break;
                        localOrder.push_back({lh, cur});
                        const uint8_t deg = grid.degree[size_t(cur)];
                        for (uint8_t d = 0; d < deg; ++d) {
                            const int32_t nb = grid.neighbors[size_t(cur)][d];
                            if (!groupMask[size_t(nb)] || filled[size_t(nb)] || lQueued[size_t(nb)]) continue;
                            const double nSpill = std::max(lh, baseFloor[size_t(nb)]);
                            if (nSpill >= capLevel - 1e-9) continue;
                            lQueued[size_t(nb)] = 1;
                            lpq.push({nSpill, nb});
                        }
                    }
                    if (localOrder.empty()) continue;

                    double lArea = 0.0, lWeighted = 0.0;
                    bool settled = false;
                    for (size_t idx = 0; idx < localOrder.size();) {
                        const double curH = localOrder[idx].first;
                        const double prevArea = lArea;
                        const double prevWeighted = lWeighted;
                        size_t gEnd = idx;
                        while (gEnd < localOrder.size() && localOrder[gEnd].first <= curH + 1e-9) {
                            const size_t c = size_t(localOrder[gEnd].second);
                            lArea += grid.area[c];
                            lWeighted += grid.area[c] * baseFloor[c];
                            ++gEnd;
                        }
                        const double nextH = gEnd < localOrder.size() ? localOrder[gEnd].first : capLevel;
                        if (lArea * nextH - lWeighted >= rem) {
                            const double solved = (rem + lWeighted) / lArea;
                            if (solved >= curH - 1e-9) {
                                for (size_t k = 0; k < gEnd; ++k) {
                                    const int32_t c = localOrder[k].second;
                                    writeOverflow(c, solved);
                                    filled[size_t(c)] = 1;
                                }
                                rem = 0.0;
                            } else {
                                for (size_t k = 0; k < idx; ++k) {
                                    const int32_t c = localOrder[k].second;
                                    writeOverflow(c, curH);
                                    filled[size_t(c)] = 1;
                                }
                                const double subRem = std::max(0.0, rem - (prevArea * curH - prevWeighted));
                                std::vector<uint8_t> subGroup(n, 0);
                                for (size_t k = idx; k < gEnd; ++k) subGroup[size_t(localOrder[k].second)] = 1;
                                std::vector<uint8_t> subQueued(n, 0);
                                std::vector<int32_t> subSills;
                                for (size_t k = 0; k < idx; ++k) {
                                    const int32_t fc = localOrder[k].second;
                                    const uint8_t deg = grid.degree[size_t(fc)];
                                    for (uint8_t d = 0; d < deg; ++d) {
                                        const int32_t nb = grid.neighbors[size_t(fc)][d];
                                        if (subGroup[size_t(nb)] && !subQueued[size_t(nb)]
                                            && baseFloor[size_t(nb)] <= curH + 1e-9) {
                                            subQueued[size_t(nb)] = 1;
                                            subSills.push_back(nb);
                                        }
                                    }
                                }
                                for (int32_t bs : basinSeeds) {
                                    if (subGroup[size_t(bs)] && !subQueued[size_t(bs)]
                                        && baseFloor[size_t(bs)] <= curH + 1e-9) {
                                        subQueued[size_t(bs)] = 1;
                                        subSills.push_back(bs);
                                    }
                                }
                                rem = self(self, subRem, curH, subGroup, std::move(subSills));
                            }
                            settled = true;
                            break;
                        }
                        idx = gEnd;
                    }
                    if (!settled) {
                        const double used = std::max(0.0, lArea * capLevel - lWeighted);
                        for (const auto& [_, c] : localOrder) {
                            writeOverflow(c, capLevel);
                            filled[size_t(c)] = 1;
                            const uint8_t deg = grid.degree[size_t(c)];
                            for (uint8_t d = 0; d < deg; ++d) {
                                const int32_t nb = grid.neighbors[size_t(c)][d];
                                if (groupMask[size_t(nb)] && !sillVisited[size_t(nb)]
                                    && baseFloor[size_t(nb)] >= capLevel - 1e-9
                                    && baseFloor[size_t(nb)] <= capLevel + 1e-9) {
                                    sillVisited[size_t(nb)] = 1;
                                    sillQueue.push_back(nb);
                                }
                            }
                        }
                        rem = std::max(0.0, rem - used);
                    }
                }
                return rem;
            };

            std::vector<uint8_t> initQueued(n, 0);
            std::vector<int32_t> initSills;
            for (size_t k = 0; k < wetEnd; ++k) {
                const int32_t oc = spillOrder[k].second;
                const uint8_t deg = grid.degree[size_t(oc)];
                for (uint8_t d = 0; d < deg; ++d) {
                    const int32_t nb = grid.neighbors[size_t(oc)][d];
                    if (inGroup[size_t(nb)] && !initQueued[size_t(nb)] && baseFloor[size_t(nb)] <= level + 1e-9) {
                        initQueued[size_t(nb)] = 1;
                        initSills.push_back(nb);
                    }
                }
            }
            for (size_t k = wetEnd; k < overflowEnd; ++k) {
                const int32_t c = spillOrder[k].second;
                if (isSeed[size_t(c)] && !initQueued[size_t(c)] && baseFloor[size_t(c)] <= level + 1e-9) {
                    initQueued[size_t(c)] = 1;
                    initSills.push_back(c);
                }
            }
            const double unplaced = spillIntoGroup(spillIntoGroup, overflowExcess, level, inGroup, std::move(initSills));
            if (unplaced > 0.0) {
                double wetArea = 0.0;
                for (size_t k = 0; k < wetEnd; ++k) wetArea += grid.area[size_t(spillOrder[k].second)];
                if (wetArea > 0.0) planet.ocean.seaLevel += unplaced / wetArea;
            }
        }
    }
    publishSphereMarineGeometry(planet, calculateTides);
}

} // namespace derivean::sim
