#include "hydrology/fn/RiversInternal.hpp"

#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>

namespace derivean::hydrology::detail {

void depositRiverLoad(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      const SedimentLoad& laid, tectonics::SurfaceExchange* transfers) {
    const grid::IcoGrid& grid = ctx.grid;
    const auto placeLocal = [&](const SedimentLoad& local, double vol) {
        const double f = local.totalFelsic(), b = local.totalBasalt();
        const double priorF = ctx.crust.sediment[i], priorB = ctx.crust.basaltSediment[i];
        ctx.crust.sediment[i] = priorF + f;
        ctx.crust.basaltSediment[i] = priorB + b;
        if (transfers) {
            transfers->depositedM3[0] += ctx.crust.sediment[i] - priorF;
            transfers->depositedM3[1] += ctx.crust.basaltSediment[i] - priorB;
        }
        ws.depositedLoad[i] += local;
        ctx.deposited += vol;
    };
    // If an endorheic land sink (below < 0, non-marine) receives more sediment in one step than
    // fits in a single basin floor cell, progressively fill {i} and its adjacent lower neighbors
    // to a common horizontal alluvial plain level H, buffered in sinkRingSpill for order invariance.
    const double laidVol = tectonics::sedimentVolume(laid.totalFelsic(), laid.totalBasalt());
    const double sinkCapVol = 300.0 * grid.area[i];
    if (below < 0 && ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, i) <= ctx.topography.elevation[i] && grid.degree[i] > 0
        && laidVol > sinkCapVol && laidVol > 0.0) {
        const uint8_t deg = grid.degree[i];
        struct PoolCell {
            double elev{};
            double area{};
            int8_t slot{}; // -1 = sink cell i, 0..deg-1 = neighbor index
        };
        std::array<PoolCell, 7> cells{};
        cells[0] = {double(ctx.topography.elevation[i]), grid.area[i], -1};
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            cells[size_t(k) + 1] = {double(ctx.topography.elevation[nb]), grid.area[nb], int8_t(k)};
        }
        const size_t count = size_t(deg) + 1;
        std::sort(cells.begin(), cells.begin() + count, [](const PoolCell& a, const PoolCell& b) {
            return a.elev < b.elev || (a.elev == b.elev && a.slot < b.slot);
        });
        double level = cells[0].elev;
        double poolArea = cells[0].area;
        double remVol = laidVol;
        for (size_t idx = 1; idx < count; ++idx) {
            if (cells[idx].elev > level) {
                const double need = poolArea * (cells[idx].elev - level);
                if (remVol <= need) {
                    level += remVol / poolArea;
                    remVol = 0.0;
                    break;
                }
                remVol -= need;
                level = cells[idx].elev;
            }
            poolArea += cells[idx].area;
        }
        if (remVol > 0.0) level += remVol / poolArea;

        std::array<double, 6> nbVol{};
        double spillVol = 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const double roomM = level - double(ctx.topography.elevation[nb]);
            if (roomM > 0.0) {
                nbVol[k] = grid.area[nb] * roomM;
                spillVol += nbVol[k];
            }
        }
        if (spillVol > 0.0) {
            const double spillShare = std::min(1.0, spillVol / laidVol);
            const SedimentLoad spill = scaleLoad(laid, spillShare);
            placeLocal(subtractLoad(laid, spill), laidVol);
            int lastIdx = -1;
            for (uint8_t k = 0; k < deg; ++k)
                if (nbVol[k] > 0.0) lastIdx = int(k);
            SedimentLoad rem = spill;
            for (uint8_t k = 0; k < deg; ++k) {
                if (!(nbVol[k] > 0.0)) continue;
                const size_t nb = size_t(grid.neighbors[i][k]);
                const bool isLast = int(k) == lastIdx;
                const double share = nbVol[k] / spillVol;
                SedimentLoad add{};
                for (size_t c = 0; c < GrainClassCount; ++c) {
                    add.felsic[c] = std::max(0.0, isLast ? rem.felsic[c] : std::min(rem.felsic[c], spill.felsic[c] * share));
                    add.basalt[c] = std::max(0.0, isLast ? rem.basalt[c] : std::min(rem.basalt[c], spill.basalt[c] * share));
                    rem.felsic[c] -= add.felsic[c];
                    rem.basalt[c] -= add.basalt[c];
                }
                if (ws.sinkRingSpill[nb].total() == 0.0 && add.total() > 0.0)
                    ws.dirtySpillCells.push_back(uint32_t(nb));
                ws.sinkRingSpill[nb] += add;
            }
            return;
        }
    }
    placeLocal(laid, laidVol);
}

void flushSinkRingSpill(HydrologyContext& ctx, RiverWorkspace& ws, std::span<tectonics::SurfaceExchange> exchange) {
    for (uint32_t idx : ws.dirtySpillCells) {
        const size_t i = size_t(idx);
        const auto sp = ws.sinkRingSpill[i];
        ws.sinkRingSpill[i] = {};
        if (sp.total() <= 0.0) continue;
        const double spF = sp.totalFelsic(), spB = sp.totalBasalt();
        const double pF = ctx.crust.sediment[i], pB = ctx.crust.basaltSediment[i];
        ctx.crust.sediment[i] = pF + spF;
        ctx.crust.basaltSediment[i] = pB + spB;
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += ctx.crust.sediment[i] - pF;
            exchange[i].depositedM3[1] += ctx.crust.basaltSediment[i] - pB;
        }
        ws.depositedLoad[i] += sp;
    }
}

} // namespace derivean::hydrology::detail
