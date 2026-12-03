#include "ocean/fn/SeaLevelInternal.hpp"

#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <queue>

namespace derivean::ocean {

void distributeMarineOverflow(planet::Planet& planet, const std::vector<HeapNode>& spillOrder,
                              std::span<const double> baseFloor, std::span<const uint8_t> isSeed,
                              const MarineFill& fill) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const auto [level, wetEnd, overflowExcess, overflowEnd] = fill;
    if (!(wetEnd < overflowEnd) || !(overflowExcess > 1e-9)) return;

    std::vector<uint8_t> inGroup(n, 0);
    for (size_t k = wetEnd; k < overflowEnd; ++k) inGroup[size_t(spillOrder[k].second)] = 1;

    auto writeOverflow = [&](int32_t c, double targetLevel) {
        const size_t ci = size_t(c);
        if (baseFloor[ci] >= targetLevel - 1e-9) return;
        if (planet.ocean.marinePoolLevel[ci] == DryWaterLevel || targetLevel > planet.ocean.marinePoolLevel[ci])
            planet.ocean.marinePoolLevel[ci] = targetLevel;
    };
    auto enqueueSillNeighbors = [&](int32_t cell, double cap, const std::vector<uint8_t>& mask,
                                    std::vector<uint8_t>& queued, std::vector<int32_t>& out) {
        const uint8_t deg = grid.degree[size_t(cell)];
        for (uint8_t d = 0; d < deg; ++d) {
            const int32_t nb = grid.neighbors[size_t(cell)][d];
            if (mask[size_t(nb)] && !queued[size_t(nb)] && baseFloor[size_t(nb)] <= cap + 1e-9) {
                queued[size_t(nb)] = 1;
                out.push_back(nb);
            }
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
                const double prevArea = lArea, prevWeighted = lWeighted;
                size_t gEnd = idx;
                while (gEnd < localOrder.size() && localOrder[gEnd].first <= curH + 1e-9) {
                    const size_t c = size_t(localOrder[gEnd++].second);
                    lArea += grid.area[c];
                    lWeighted += grid.area[c] * baseFloor[c];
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
                        for (size_t k = 0; k < idx; ++k)
                            enqueueSillNeighbors(localOrder[k].second, curH, subGroup, subQueued, subSills);
                        for (int32_t bs : basinSeeds) {
                            if (subGroup[size_t(bs)] && !subQueued[size_t(bs)] && baseFloor[size_t(bs)] <= curH + 1e-9) {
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
                            && baseFloor[size_t(nb)] >= capLevel - 1e-9 && baseFloor[size_t(nb)] <= capLevel + 1e-9) {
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
    for (size_t k = 0; k < wetEnd; ++k)
        enqueueSillNeighbors(spillOrder[k].second, level, inGroup, initQueued, initSills);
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

} // namespace derivean::ocean
