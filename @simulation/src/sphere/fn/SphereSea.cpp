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

    // Priority-Flood spill levels from the marine seeds (docs/credits/landscape.md).
    using HeapNode = std::pair<double, int32_t>;
    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> pq;
    std::vector<uint8_t> queued(n, 0);
    int32_t deepestCell = 0;
    for (size_t i = 0; i < n; ++i) {
        if (planet.elevation[i] < planet.elevation[size_t(deepestCell)]) deepestCell = int32_t(i);
        const double hf = planet.felsic[i] / grid.area[i];
        if (hf < 9000.0) {
            queued[i] = 1;
            pq.push({double(planet.elevation[i]), int32_t(i)});
        }
    }
    if (pq.empty()) {
        queued[size_t(deepestCell)] = 1;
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
    for (size_t i = 0; i < spillOrder.size();) {
        const double curSpill = spillOrder[i].first;
        const double oldVolume = areaBelow * curSpill - weighted;
        size_t gEnd = i;
        while (gEnd < spillOrder.size() && spillOrder[gEnd].first <= curSpill + 1e-9) {
            const int32_t c = spillOrder[gEnd].second;
            const double a = grid.area[size_t(c)];
            areaBelow += a;
            weighted += a * double(planet.elevation[size_t(c)]);
            ++gEnd;
        }
        const double nextSpill = gEnd < spillOrder.size() ? spillOrder[gEnd].first : 1e30;
        if (areaBelow * nextSpill - weighted >= marineWater) {
            const double solved = (marineWater + weighted) / areaBelow;
            if (solved > curSpill || i == 0) {
                level = solved;
                wetEnd = gEnd;
            } else {
                // Keep the supplying ocean at the sill during partial overflow. For simultaneous
                // spills at this grid height use the new group's combined hypsometry below the sill.
                // Only the excess is pooled, with a separate head and no ocean tides.
                level = curSpill;
                wetEnd = i;
                const double excess = marineWater - oldVolume;
                if (excess <= 0.0) break;
                std::vector<int32_t> reached;
                reached.reserve(gEnd - i);
                for (size_t k = i; k < gEnd; ++k) reached.push_back(spillOrder[k].second);
                std::sort(reached.begin(), reached.end(), [&](int32_t a, int32_t b) {
                    return planet.elevation[size_t(a)] < planet.elevation[size_t(b)];
                });
                double subArea = 0.0, subWeighted = 0.0;
                double pool = curSpill;
                for (size_t r = 0; r < reached.size();) {
                    const double h = double(planet.elevation[size_t(reached[r])]);
                    while (r < reached.size() && double(planet.elevation[size_t(reached[r])]) <= h + 1e-9) {
                        const size_t c = size_t(reached[r]);
                        const double a = grid.area[c];
                        subArea += a;
                        subWeighted += a * double(planet.elevation[c]);
                        ++r;
                    }
                    const double nextH = r < reached.size() ? double(planet.elevation[size_t(reached[r])]) : curSpill;
                    if (subArea * nextH - subWeighted >= excess) {
                        pool = std::min(curSpill, (excess + subWeighted) / subArea);
                        break;
                    }
                }
                for (int32_t c : reached)
                    if (planet.elevation[size_t(c)] < pool) planet.marinePoolLevel[size_t(c)] = pool;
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
