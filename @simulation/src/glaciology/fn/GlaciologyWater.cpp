#include "glaciology/fn/GlaciologyWater.hpp"

#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/ShallowIceLake.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::glaciology {
static_assert(uint8_t(WetKind::Dry) == WetKindDry && uint8_t(WetKind::Marine) == WetKindMarine
              && uint8_t(WetKind::Freshwater) == WetKindFreshwater);
namespace {

void applyMarineCellDelta(std::vector<double>& marineCellM3, double deltaIceWaterM3) {
    if (deltaIceWaterM3 == 0.0 || marineCellM3.empty()) return;
    double marineSum = 0.0, maxVal = -1.0;
    size_t maxIdx = 0;
    for (size_t i = 0; i < marineCellM3.size(); ++i) {
        marineSum += marineCellM3[i];
        if (marineCellM3[i] > maxVal) { maxVal = marineCellM3[i]; maxIdx = i; }
    }
    if (marineSum > 0.0) {
        const double scale = std::max(0.0, 1.0 - deltaIceWaterM3 / marineSum);
        double newSum = 0.0;
        for (double& cell : marineCellM3) { cell *= scale; newSum += cell; }
        marineCellM3[maxIdx] = std::max(0.0, marineCellM3[maxIdx] + ((marineSum - deltaIceWaterM3) - newSum));
    } else if (deltaIceWaterM3 < 0.0) {
        const double share = (-deltaIceWaterM3) / double(marineCellM3.size());
        for (double& cell : marineCellM3) cell += share;
    }
}

void settleInitialFreshwaterHeads(const GlaciologyContext& ctx, std::span<const uint8_t> wetKind,
                                  std::span<double> waterSurfaceM) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    std::vector<double> hInit;
    if (ctx.ice.thicknessM.size() == n) {
        hInit.resize(n);
        for (size_t i = 0; i < n; ++i) hInit[i] = std::max(0.0, double(ctx.ice.thicknessM[i]));
    }
    std::vector<uint8_t> vis(n, 0u), inBasin(n, 0u);
    std::vector<size_t> q, basin;
    const bool hasLvl = ctx.freshwaterLevel.size() == n;
    for (size_t seed = 0; seed < n; ++seed) {
        if (vis[seed] != 0u || wetKind[seed] != WetKindFreshwater) continue;
        q.clear(); basin.clear();
        vis[seed] = 1u; inBasin[seed] = 1u; q.push_back(seed); basin.push_back(seed);
        for (size_t h = 0; h < q.size(); ++h) {
            const size_t u = q[h];
            for (uint8_t k = 0; k < grid.degree[u]; ++k) {
                const size_t nb = size_t(grid.neighbors[u][k]);
                if (vis[nb] != 0u || wetKind[nb] != WetKindFreshwater) continue;
                vis[nb] = 1u; inBasin[nb] = 1u; q.push_back(nb); basin.push_back(nb);
            }
        }
        double totalVol = 0.0;
        const double refLvl = hasLvl ? ctx.freshwaterLevel[basin[0]] : -std::numeric_limits<double>::infinity();
        bool matchesSettled = hasLvl && refLvl > double(ctx.elevation[basin[0]]);
        for (size_t u : basin) {
            const double bed = double(ctx.elevation[u]), area = std::max(1.0, grid.area[u]);
            const double vol = std::max(0.0, ctx.freshwaterCellM3[u]);
            totalVol += vol;
            const double stockHead = bed + vol / area;
            const double scale = std::max({1.0, std::abs(bed), std::abs(stockHead)});
            if (!hasLvl || std::abs(ctx.freshwaterLevel[u] - refLvl) > 4.0 * std::numeric_limits<double>::epsilon() * scale
                || std::abs(stockHead - refLvl) > 4.0 * std::numeric_limits<double>::epsilon() * scale)
                matchesSettled = false;
        }
        if (!matchesSettled && totalVol > 0.0) {
            std::sort(basin.begin(), basin.end(), [&](size_t a, size_t b) { return ctx.elevation[a] < ctx.elevation[b]; });
            double area = 0.0, rem = totalVol, head = double(ctx.elevation[basin[0]]);
            for (size_t idx = 0; idx < basin.size(); ++idx) {
                const double z = double(ctx.elevation[basin[idx]]), layer = (z - head) * area;
                if (idx > 0 && rem <= layer) { head += rem / area; rem = 0.0; break; }
                rem -= layer; head = z; area += std::max(1.0, grid.area[basin[idx]]);
            }
            if (rem > 0.0 && area > 0.0) head += rem / area;
            const double spill = lowestBareDrySpillSill(grid, ctx.elevation, wetKind, hInit, waterSurfaceM, inBasin, basin, head);
            if (spill < head) head = spill;
            for (size_t u : basin) waterSurfaceM[u] = std::max(double(ctx.elevation[u]), head);
        }
        for (size_t u : basin) inBasin[u] = 0u;
    }
}

} // namespace

double initialFreshwaterVolumeM3(const GlaciologyContext& ctx) {
    if (ctx.freshwaterVolumeM3 != nullptr) return std::max(0.0, *ctx.freshwaterVolumeM3);
    if (!ctx.freshwaterCellM3.empty())
        return std::max(0.0, std::accumulate(ctx.freshwaterCellM3.begin(), ctx.freshwaterCellM3.end(), 0.0));
    return 0.0;
}

void classifySubmergedCells(const GlaciologyContext& ctx, bool hasOcean,
                            std::span<uint8_t> submergedMask, std::span<uint8_t> wetKind,
                            std::span<double> waterSurfaceM, core::Workers* workers) {
    const size_t n = size_t(ctx.grid.cells);
    auto classify = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double bed = double(ctx.elevation[i]);
            const double area = std::max(1.0, ctx.grid.area[i]);
            const double marineLvl = ocean::marineLevelAt(ctx.ocean, ctx.elevation, i);
            const bool hasMarineCell = (i < ctx.ocean.marineCellM3.size() && ctx.ocean.marineCellM3[i] > 0.0);
            const bool isMarine = (hasOcean && ctx.ocean.oceanWet[i] != 0) || (marineLvl > bed) || hasMarineCell;

            const double freshLvl = (i < ctx.freshwaterLevel.size()) ? ctx.freshwaterLevel[i] : ocean::DryWaterLevel;
            const bool hasFreshCell = (i < ctx.freshwaterCellM3.size() && ctx.freshwaterCellM3[i] > 0.0);
            const bool isFresh = (freshLvl > bed) || hasFreshCell;

            if (!isMarine && !isFresh) {
                submergedMask[i] = 0u;
                wetKind[i] = uint8_t(WetKind::Dry);
                waterSurfaceM[i] = bed;
                continue;
            }
            double marineHead = bed;
            if (marineLvl > bed) marineHead = marineLvl;
            else if (hasOcean && ctx.ocean.oceanWet[i] != 0) marineHead = std::max(bed, ctx.ocean.seaLevel);
            else if (hasMarineCell) marineHead = bed + ctx.ocean.marineCellM3[i] / area;

            double freshHead = bed;
            if (hasFreshCell) {
                const double stockHead = bed + ctx.freshwaterCellM3[i] / area;
                const double scale = std::max({1.0, std::abs(bed), std::abs(stockHead)});
                freshHead = (freshLvl > bed && std::abs(freshLvl - stockHead) <= 4.0 * std::numeric_limits<double>::epsilon() * scale)
                    ? freshLvl : stockHead;
            } else if (freshLvl > bed) {
                freshHead = freshLvl;
            }

            submergedMask[i] = 1u;
            if (isFresh && (!isMarine || freshHead > marineHead)) {
                wetKind[i] = uint8_t(WetKind::Freshwater);
                waterSurfaceM[i] = freshHead;
            } else {
                wetKind[i] = uint8_t(WetKind::Marine);
                waterSurfaceM[i] = marineHead;
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), classify, 512);
    else classify(0, int(n));
    if (ctx.freshwaterCellM3.size() == n && hasFreshwaterCells(wetKind))
        settleInitialFreshwaterHeads(ctx, wetKind, waterSurfaceM);
}

void applyGlaciologyWaterTransfers(GlaciologyContext& ctx, std::span<const uint8_t> wetKind,
                                   std::span<const double> calvedIceM3,
                                   std::span<const double> waterSurfaceM,
                                   double deltaIceWaterM3, bool hasNonCalvingOceanExchange) {
    const size_t n = wetKind.size();
    const bool hasFreshCells = ctx.freshwaterCellM3.size() == n;
    const bool hasFreshLevels = ctx.freshwaterLevel.size() == n && waterSurfaceM.size() == n;
    const bool hasMarineCells = ctx.localSurface && ctx.ocean.marineCellM3.size() == n;
    const bool canCreditFresh = hasFreshCells || (ctx.freshwaterVolumeM3 != nullptr);

    double totalFreshCalvedM3 = 0.0, totalMarineCalvedM3 = 0.0, maxFreshCalved = -1.0;
    size_t maxFreshIdx = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!(calvedIceM3[i] > 0.0)) continue;
        const double calvedWaterM3 = calvedIceM3[i] * IceToWaterRatio;
        if (wetKind[i] == uint8_t(WetKind::Freshwater)) {
            totalFreshCalvedM3 += calvedWaterM3;
            if (calvedWaterM3 > maxFreshCalved) { maxFreshCalved = calvedWaterM3; maxFreshIdx = i; }
        } else if (wetKind[i] == uint8_t(WetKind::Marine)) {
            if (hasMarineCells) ctx.ocean.marineCellM3[i] += calvedWaterM3;
            totalMarineCalvedM3 += calvedWaterM3;
        }
    }

    // Credit freshwater basins hydrostatically across connected lake cells and publish updated lake heads.
    if (totalFreshCalvedM3 > 0.0 && (hasFreshCells || hasFreshLevels)) {
        std::vector<uint8_t> vis(n, 0u);
        std::vector<size_t> q, basin;
        for (size_t seed = 0; seed < n; ++seed) {
            if (vis[seed] != 0u || wetKind[seed] != uint8_t(WetKind::Freshwater) || !(calvedIceM3[seed] > 0.0)) continue;
            q.clear(); basin.clear();
            vis[seed] = 1u; q.push_back(seed); basin.push_back(seed);
            for (size_t h = 0; h < q.size(); ++h) {
                const size_t u = q[h];
                for (uint8_t k = 0; k < ctx.grid.degree[u]; ++k) {
                    const size_t nb = size_t(ctx.grid.neighbors[u][k]);
                    if (vis[nb] != 0u || wetKind[nb] != uint8_t(WetKind::Freshwater)) continue;
                    vis[nb] = 1u; q.push_back(nb); basin.push_back(nb);
                }
            }
            double basinCalvedW = 0.0, basinArea = 0.0;
            for (size_t u : basin) {
                if (calvedIceM3[u] > 0.0) basinCalvedW += calvedIceM3[u] * IceToWaterRatio;
                basinArea += ctx.grid.area[u];
                if (hasFreshLevels) ctx.freshwaterLevel[u] = waterSurfaceM[u];
            }
            if (hasFreshCells && basinCalvedW > 0.0 && basinArea > 0.0) {
                double distributed = 0.0;
                for (size_t k = 0; k + 1 < basin.size(); ++k) {
                    const size_t u = basin[k];
                    const double share = basinCalvedW * (ctx.grid.area[u] / basinArea);
                    ctx.freshwaterCellM3[u] += share;
                    distributed += share;
                }
                ctx.freshwaterCellM3[basin.back()] += (basinCalvedW - distributed);
            }
        }
    }

    double freshCreditedM3 = canCreditFresh ? totalFreshCalvedM3 : 0.0;
    const double marineCreditedM3 = hasMarineCells ? totalMarineCalvedM3 : 0.0;
    // When only inland lake calving changed the ice sheet (zero ocean MB/melt/marine calving),
    // absorb the O(1e-7) float-thickness quantization residual in the lake receiver so the
    // disconnected ocean reservoir stays bit-exact untouched while total mass closes identically.
    if (!hasNonCalvingOceanExchange && totalMarineCalvedM3 == 0.0 && freshCreditedM3 > 0.0 && deltaIceWaterM3 < 0.0) {
        const double exactFreshM3 = -deltaIceWaterM3;
        const double quantResidual = exactFreshM3 - freshCreditedM3;
        if (!hasFreshCells || (ctx.freshwaterCellM3[maxFreshIdx] + quantResidual >= 0.0)) {
            if (hasFreshCells) ctx.freshwaterCellM3[maxFreshIdx] += quantResidual;
            freshCreditedM3 = exactFreshM3;
        }
    }
    if (ctx.freshwaterVolumeM3 != nullptr && freshCreditedM3 > 0.0)
        *ctx.freshwaterVolumeM3 += freshCreditedM3;

    const double remainingMarineDrawdownM3 = deltaIceWaterM3 + freshCreditedM3 + marineCreditedM3;
    if (ctx.localSurface && !ctx.ocean.marineCellM3.empty() && remainingMarineDrawdownM3 != 0.0)
        applyMarineCellDelta(ctx.ocean.marineCellM3, remainingMarineDrawdownM3);

    if (deltaIceWaterM3 != 0.0)
        ctx.ocean.surfaceWater = std::max(0.0, ctx.ocean.surfaceWater - deltaIceWaterM3);
}

} // namespace derivean::glaciology
