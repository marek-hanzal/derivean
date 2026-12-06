#include "glaciology/fn/ShallowIceLake.hpp"

#include "glaciology/constant/Ice.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <utility>

namespace derivean::glaciology {
namespace {

bool isBareDryOverflowSill(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                           std::span<const uint8_t> wetKind, std::span<const double> hState,
                           std::span<const double> waterSurfaceM, std::span<const uint8_t> inBasin,
                           size_t nb, double zNb) noexcept {
    const uint8_t deg = grid.degree[nb];
    for (uint8_t k = 0; k < deg; ++k) {
        const size_t v = size_t(grid.neighbors[nb][k]);
        if (inBasin[v] == 1u) continue;
        double vSurf = double(bedElevationM[v]);
        if (wetKind[v] == WetKindDry) {
            if (!hState.empty() && hState[v] > 0.0) vSurf += hState[v];
        } else {
            vSurf = std::max(vSurf, waterSurfaceM[v]);
        }
        if (vSurf < zNb) return true;
    }
    return false;
}

void collectFreshBasin(const grid::IcoGrid& grid, std::span<const uint8_t> wetKind, size_t seed,
                       FreshwaterLakeScratch& sc) {
    sc.queue.clear();
    sc.basin.clear();
    sc.visited[seed] = 1u;
    sc.inBasin[seed] = 1u;
    sc.queue.push_back(seed);
    sc.basin.push_back(seed);
    for (size_t head = 0; head < sc.queue.size(); ++head) {
        const size_t u = sc.queue[head];
        const uint8_t deg = grid.degree[u];
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[u][k]);
            if (sc.visited[nb] != 0u || wetKind[nb] != WetKindFreshwater) continue;
            sc.visited[nb] = 1u;
            sc.inBasin[nb] = 1u;
            sc.queue.push_back(nb);
            sc.basin.push_back(nb);
        }
    }
}

} // namespace

double lowestBareDrySpillSill(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                              std::span<const uint8_t> wetKind, std::span<const double> hState,
                              std::span<const double> waterSurfaceM, std::span<const uint8_t> inBasin,
                              const std::vector<size_t>& basin, double headLimit) {
    double minSill = std::numeric_limits<double>::infinity();
    for (size_t u : basin) {
        const uint8_t deg = grid.degree[u];
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[u][k]);
            if (inBasin[nb] != 0u || wetKind[nb] != WetKindDry) continue;
            if (!hState.empty() && hState[nb] > 0.0) continue;
            const double zNb = double(bedElevationM[nb]);
            if (zNb <= headLimit && isBareDryOverflowSill(grid, bedElevationM, wetKind, hState, waterSurfaceM, inBasin, nb, zNb))
                minSill = std::min(minSill, zNb);
        }
    }
    return minSill;
}

bool hasFreshwaterCells(std::span<const uint8_t> wetKind) noexcept {
    for (uint8_t w : wetKind)
        if (w == WetKindFreshwater) return true;
    return false;
}

double prepareFreshwaterLakeCoupling(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                                     std::span<const uint8_t> wetKind, std::span<const double> hState,
                                     std::span<const double> waterSurfaceM,
                                     std::span<const double> edgeCalvingM2Yr,
                                     std::span<const double> edgeRateM3Yr,
                                     std::span<double> lakeCapM2, FreshwaterLakeScratch& sc) {
    const size_t n = size_t(grid.cells), nEdges = grid.edges.size();
    std::fill(lakeCapM2.begin(), lakeCapM2.end(), 0.0);
    sc.cellInRate.assign(n, 0.0);
    bool anyFreshInflow = false;
    for (size_t eIdx = 0; eIdx < nEdges; ++eIdx) {
        if (!(edgeCalvingM2Yr[eIdx] > 0.0)) continue;
        const double q = edgeRateM3Yr[eIdx];
        if (q == 0.0) continue;
        const grid::IcoEdge& e = grid.edges[eIdx];
        const size_t recv = q > 0.0 ? size_t(e.right) : size_t(e.left);
        if (wetKind[recv] != WetKindFreshwater) continue;
        sc.cellInRate[recv] += std::abs(q);
        anyFreshInflow = true;
    }
    if (!anyFreshInflow) return 0.0;

    sc.visited.assign(n, 0u);
    sc.inBasin.assign(n, 0u);
    for (size_t seed = 0; seed < n; ++seed) {
        if (sc.visited[seed] != 0u || wetKind[seed] != WetKindFreshwater || !(sc.cellInRate[seed] > 0.0)) continue;
        collectFreshBasin(grid, wetKind, seed, sc);
        double basinArea = 0.0, basinHead = -std::numeric_limits<double>::infinity(), basinInRate = 0.0;
        for (size_t u : sc.basin) {
            basinArea += grid.area[u];
            basinHead = std::max(basinHead, waterSurfaceM[u]);
            basinInRate += sc.cellInRate[u];
        }
        const double spillSill = lowestBareDrySpillSill(
            grid, bedElevationM, wetKind, hState, waterSurfaceM, sc.inBasin, sc.basin, basinHead + 1.0e-9);
        if (basinArea > 0.0 && basinInRate > 0.0 && !(spillSill <= basinHead + 1.0e-9)) {
            for (size_t u : sc.basin) {
                if (sc.cellInRate[u] > 0.0)
                    lakeCapM2[u] = (basinArea * (sc.cellInRate[u] / basinInRate)) / IceToWaterRatio;
            }
        }
        for (size_t u : sc.basin) sc.inBasin[u] = 0u;
    }

    double maxGapRateYr = 0.0;
    for (size_t eIdx = 0; eIdx < nEdges; ++eIdx) {
        if (!(edgeCalvingM2Yr[eIdx] > 0.0)) continue;
        const double q = edgeRateM3Yr[eIdx];
        if (q == 0.0) continue;
        const grid::IcoEdge& e = grid.edges[eIdx];
        const size_t donor = q > 0.0 ? size_t(e.left) : size_t(e.right);
        const size_t recv = q > 0.0 ? size_t(e.right) : size_t(e.left);
        if (!(lakeCapM2[recv] > 0.0)) continue;
        const double gap = (double(bedElevationM[donor]) + hState[donor]) - waterSurfaceM[recv];
        if (!(gap > 0.0)) continue;
        const double donorDropYr = std::abs(q) / std::max(1.0, grid.area[donor]);
        const double lakeRiseYr = sc.cellInRate[recv] / lakeCapM2[recv];
        maxGapRateYr = std::max(maxGapRateYr, (donorDropYr + lakeRiseYr) / std::max(1.0e-3, gap));
    }
    return maxGapRateYr;
}

void advanceFreshwaterLakeHeads(const grid::IcoGrid& grid, std::span<const float> bedElevationM,
                                std::span<const uint8_t> wetKind, std::span<const double> hState,
                                std::span<const double> wsIn, std::span<const double> calvedByCellM3,
                                std::span<double> wsOut, FreshwaterLakeScratch& sc) {
    const size_t n = size_t(grid.cells);
    std::copy_n(wsIn.data(), n, wsOut.data());
    bool anyCalved = false;
    for (size_t i = 0; i < n; ++i) {
        if (wetKind[i] == WetKindFreshwater && calvedByCellM3[i] > 0.0) { anyCalved = true; break; }
    }
    if (!anyCalved) return;

    sc.visited.assign(n, 0u);
    sc.inBasin.assign(n, 0u);
    using HeapEntry = std::pair<double, size_t>;
    for (size_t seed = 0; seed < n; ++seed) {
        if (sc.visited[seed] != 0u || wetKind[seed] != WetKindFreshwater || !(calvedByCellM3[seed] > 0.0)) continue;
        collectFreshBasin(grid, wetKind, seed, sc);
        double dIceBasin = 0.0, curArea = 0.0, curLevel = -std::numeric_limits<double>::infinity();
        double minBareDry = std::numeric_limits<double>::infinity();
        for (size_t u : sc.basin) {
            dIceBasin += std::max(0.0, calvedByCellM3[u]);
            curArea += grid.area[u];
            curLevel = std::max(curLevel, wsIn[u]);
            const uint8_t deg = grid.degree[u];
            for (uint8_t k = 0; k < deg; ++k) {
                const size_t nb = size_t(grid.neighbors[u][k]);
                if (sc.inBasin[nb] == 0u && wetKind[nb] == WetKindDry && !(hState[nb] > 0.0))
                    minBareDry = std::min(minBareDry, double(bedElevationM[nb]));
            }
        }
        const double dWater = dIceBasin * IceToWaterRatio;
        double newLevel = curLevel;
        if (dWater > 0.0 && curArea > 0.0) {
            const double directLevel = curLevel + dWater / curArea;
            if (directLevel <= minBareDry) {
                newLevel = directLevel;
            } else {
                // Local Priority-Flood over bare-dry terraces; cap at first overflow sill.
                std::priority_queue<HeapEntry, std::vector<HeapEntry>, std::greater<HeapEntry>> heap;
                sc.touched.assign(sc.basin.begin(), sc.basin.end());
                for (size_t u : sc.basin) {
                    const uint8_t deg = grid.degree[u];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const size_t nb = size_t(grid.neighbors[u][k]);
                        if (sc.inBasin[nb] != 0u || wetKind[nb] != WetKindDry || hState[nb] > 0.0) continue;
                        sc.inBasin[nb] = 2u;
                        sc.touched.push_back(nb);
                        heap.emplace(double(bedElevationM[nb]), nb);
                    }
                }
                double remVol = dWater;
                while (!heap.empty()) {
                    const auto [zNb, nb] = heap.top();
                    const double volToZ = std::max(0.0, zNb - curLevel) * curArea;
                    if (remVol <= volToZ) { curLevel += remVol / curArea; remVol = 0.0; break; }
                    heap.pop();
                    remVol -= volToZ;
                    curLevel = std::max(curLevel, zNb);
                    if (isBareDryOverflowSill(grid, bedElevationM, wetKind, hState, wsIn, sc.inBasin, nb, zNb)) {
                        remVol = 0.0;
                        break;
                    }
                    sc.inBasin[nb] = 1u;
                    curArea += grid.area[nb];
                    const uint8_t deg = grid.degree[nb];
                    for (uint8_t k = 0; k < deg; ++k) {
                        const size_t nxt = size_t(grid.neighbors[nb][k]);
                        if (sc.inBasin[nxt] != 0u || wetKind[nxt] != WetKindDry || hState[nxt] > 0.0) continue;
                        sc.inBasin[nxt] = 2u;
                        sc.touched.push_back(nxt);
                        heap.emplace(double(bedElevationM[nxt]), nxt);
                    }
                }
                if (remVol > 0.0) curLevel += remVol / curArea;
                newLevel = curLevel;
                for (size_t idx : sc.touched) sc.inBasin[idx] = 0u;
            }
        }
        for (size_t u : sc.basin) {
            wsOut[u] = newLevel;
            sc.inBasin[u] = 0u;
        }
    }
}

} // namespace derivean::glaciology
