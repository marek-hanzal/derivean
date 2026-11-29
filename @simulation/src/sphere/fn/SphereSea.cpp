// Cohesive Priority-Flood planetary sea-level solver & scoped recursive sub-sill overflow (~368 lines).
#include "sphere/fn/SpherePlanet.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <queue>

namespace derivean::sim {

void solveSphereSeaLevel(SpherePlanet& planet, double freshwaterVolume) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    planet.marinePoolLevel.assign(n, DryWaterLevel);
    const double marineWater = planet.surfaceWater - freshwaterVolume;
    if (marineWater <= 0.0 || n == 0) {
        planet.seaLevel = -1e5;
        planet.oceanWet.assign(n, 0);
        planet.oceanMask.assign(n, 0.0f);
        planet.tideMoments = {};
        return;
    }

    // Effective storage floor per cell (dry bed OR preexisting standing freshwater surface).
    // Hydraulic connectivity (`pq` / `spillOrder`) ALWAYS uses dry bedrock `planet.elevation` so a raised
    // lake surface never acts as a solid dam when a separating sill subsides below both heads, while
    // `baseFloor` in volume closure conserves preexisting lake water on both merge and overflow (DREV-015).
    std::vector<double> baseFloor(n, 0.0);
    const bool hasFresh = planet.freshwaterLevel.size() == n;
    for (size_t i = 0; i < n; ++i) {
        const double elev = double(planet.elevation[i]);
        const double fw = hasFresh && planet.freshwaterLevel[i] > DryWaterLevel + 1.0f
            ? double(planet.freshwaterLevel[i]) : -1e30;
        baseFloor[i] = std::max(elev, fw);
    }

    // Priority-Flood spill levels from the marine seeds (docs/credits/landscape.md).
    using HeapNode = std::pair<double, int32_t>;
    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> pq;
    std::vector<uint8_t> queued(n, 0);
    std::vector<uint8_t> isSeed(n, 0);
    int32_t deepestCell = 0;
    for (size_t i = 0; i < n; ++i) {
        if (planet.elevation[i] < planet.elevation[size_t(deepestCell)]) deepestCell = int32_t(i);
        const double hf = planet.felsic[i] / grid.area[i];
        if (hf < 9000.0) {
            queued[i] = 1;
            isSeed[i] = 1;
            pq.push({double(planet.elevation[i]), int32_t(i)});
        }
    }
    if (pq.empty()) {
        queued[size_t(deepestCell)] = 1;
        isSeed[size_t(deepestCell)] = 1;
        pq.push({double(planet.elevation[size_t(deepestCell)]), deepestCell});
    }

    std::vector<HeapNode> spillOrder;
    spillOrder.reserve(n);
    while (!pq.empty()) {
        const auto [spillH, cur] = pq.top();
        pq.pop();
        spillOrder.push_back({spillH, cur});
        const uint8_t deg = grid.degree[size_t(cur)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(cur)][k];
            if (queued[size_t(nb)]) continue;
            queued[size_t(nb)] = 1;
            pq.push({std::max(spillH, double(planet.elevation[size_t(nb)])), nb});
        }
    }

    double areaBelow = 0.0, weighted = 0.0;
    double level = spillOrder[0].first;
    size_t wetEnd = spillOrder.size();
    bool spillOverflow = false;
    double overflowExcess = 0.0;
    size_t overflowStart = 0;
    size_t overflowEnd = 0;
    for (size_t i = 0; i < spillOrder.size();) {
        const double curSpill = spillOrder[i].first;
        const double oldVolume = areaBelow * curSpill - weighted;
        size_t gEnd = i;
        while (gEnd < spillOrder.size() && spillOrder[gEnd].first <= curSpill + 1e-9) {
            const int32_t c = spillOrder[gEnd].second;
            const double a = grid.area[size_t(c)];
            areaBelow += a;
            weighted += a * baseFloor[size_t(c)];
            ++gEnd;
        }
        const double nextSpill = gEnd < spillOrder.size() ? spillOrder[gEnd].first : 1e30;
        if (areaBelow * nextSpill - weighted >= marineWater) {
            const double solved = (marineWater + weighted) / areaBelow;
            if (solved > curSpill) {
                level = solved;
                wetEnd = gEnd;
            } else {
                // Keep the supplying ocean at the sill during partial overflow (`oceanWet` strictly
                // graph-connected across [0, i)), while spilled excess fills breached sub-sill basins
                // into `marinePoolLevel` via scoped recursive Priority-Flood (DREV-015).
                level = curSpill;
                wetEnd = i;
                spillOverflow = true;
                overflowExcess = std::max(0.0, marineWater - oldVolume);
                overflowStart = i;
                overflowEnd = gEnd;
            }
            break;
        }
        i = gEnd;
    }
    planet.seaLevel = level;

    // Exact connected wet ocean mask (NO shoreline dilation) + its degree-1/2/3 tide moments (DREV-015/041).
    planet.oceanWet.assign(n, 0);
    WetTideMoments moments{};
    moments.radius = PlanetRadius + planet.seaLevel;
    for (size_t k = 0; k < wetEnd; ++k) {
        const size_t c = size_t(spillOrder[k].second);
        if (double(planet.elevation[c]) >= level) continue;
        planet.oceanWet[c] = 1;
        if (hasFresh) planet.freshwaterLevel[c] = DryWaterLevel;
        const double a = grid.area[c];
        const Vec3 u = grid.centre[c];
        const double uv[3]{u.x, u.y, u.z};
        moments.wetArea += a;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] += a * uv[p];
            for (int q = 0; q < 3; ++q) {
                const double au = a * uv[p] * uv[q];
                moments.m2[p][q] += au;
                for (int r = 0; r < 3; ++r) {
                    moments.m3[p][q][r] += au * uv[r];
                }
            }
        }
    }

    if (spillOverflow) {
        std::vector<uint8_t> inGroup(n, 0);
        double totalExcess = overflowExcess;
        for (size_t k = overflowStart; k < overflowEnd; ++k) {
            const size_t c = size_t(spillOrder[k].second);
            inGroup[c] = 1;
            // Any preexisting inland lake standing above the breached sill drains down to `level`.
            if (baseFloor[c] > level + 1e-9) {
                totalExcess += (baseFloor[c] - level) * grid.area[c];
                baseFloor[c] = level;
                if (hasFresh) planet.freshwaterLevel[c] = float(DryWaterLevel);
                if (double(planet.elevation[c]) < level - 1e-9) planet.marinePoolLevel[c] = level;
            }
        }

        if (totalExcess > 1e-9) {
            auto writeOverflow = [&](int32_t c, double targetLevel) {
                const size_t ci = size_t(c);
                if (baseFloor[ci] >= targetLevel - 1e-9) return;
                if (planet.marinePoolLevel[ci] == DryWaterLevel || targetLevel > planet.marinePoolLevel[ci]) {
                    planet.marinePoolLevel[ci] = targetLevel;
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
            for (size_t k = overflowStart; k < overflowEnd; ++k) {
                const int32_t c = spillOrder[k].second;
                if (isSeed[size_t(c)] && !initQueued[size_t(c)] && baseFloor[size_t(c)] <= level + 1e-9) {
                    initQueued[size_t(c)] = 1;
                    initSills.push_back(c);
                }
            }
            (void)spillIntoGroup(spillIntoGroup, totalExcess, level, inGroup, std::move(initSills));
        }
    }
    if (moments.wetArea > 0.0) {
        const double invA = 1.0 / moments.wetArea;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] *= invA;
            for (int q = 0; q < 3; ++q) {
                moments.m2[p][q] *= invA;
                for (int r = 0; r < 3; ++r) {
                    moments.m3[p][q][r] *= invA;
                }
            }
        }
    }
    planet.tideMoments = moments;

    // Dilate visual oceanMask by 1 ring onto immediate shoreline cells touching open ocean so coastal coves, beaches &
    // fjords flood naturally, while atmosphere evaporation & tide volume conservation strictly read `oceanWet`!
    planet.oceanMask.assign(n, 0.0f);
    for (size_t i = 0; i < n; ++i) {
        if (planet.oceanWet[i]) {
            planet.oceanMask[i] = 1.0f;
            continue;
        }
        if (planet.marinePoolLevel[i] != DryWaterLevel) continue;
        const uint8_t deg = grid.degree[i];
        for (uint8_t k = 0; k < deg; ++k) {
            if (planet.oceanWet[size_t(grid.neighbors[i][k])]) {
                planet.oceanMask[i] = 1.0f;
                break;
            }
        }
    }
}

} // namespace derivean::sim
