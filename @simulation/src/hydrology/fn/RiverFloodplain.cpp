#include "hydrology/fn/RiversInternal.hpp"

#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>

namespace derivean::hydrology::detail {

std::array<double, GrainClassCount> coverGrainSharesAt(const HydrologyContext& ctx, size_t cell, bool basalt) {
    const auto& fallback = basalt ? BasaltCoverGrainShare : FelsicCoverGrainShare;
    const auto& sharesVec = basalt ? ctx.crust.basaltSurfaceGrainShares : ctx.crust.surfaceGrainShares;
    if (cell < sharesVec.size()) {
        const auto& s = sharesVec[cell];
        const double s0 = std::max(0.0, double(s[0])), s1 = std::max(0.0, double(s[1]));
        const double s2 = std::max(0.0, double(s[2])), s3 = std::max(0.0, double(s[3]));
        const double sum = s0 + s1 + s2 + s3;
        if (sum > 0.0) return {s0 / sum, s1 / sum, s2 / sum, s3 / sum};
    }
    if (cell < ctx.hydrology.sedimentBudgetM3.size()) {
        const auto& b = ctx.hydrology.sedimentBudgetM3[cell].volumeM3;
        const double coarse = basalt ? std::max(0.0, b[2]) : std::max(0.0, b[0]);
        const double fine = basalt ? std::max(0.0, b[3]) : std::max(0.0, b[1]);
        const double tot = coarse + fine;
        if (tot > 0.0) {
            const double fineFrac = fine / tot;
            const double coarseFrac = coarse / tot;
            const double defFine = fallback[GrainClay] + fallback[GrainSilt];
            const double defCoarse = fallback[GrainSand] + fallback[GrainGravel];
            return {
                fineFrac * (fallback[GrainClay] / defFine),
                fineFrac * (fallback[GrainSilt] / defFine),
                coarseFrac * (fallback[GrainSand] / defCoarse),
                coarseFrac * (fallback[GrainGravel] / defCoarse),
            };
        }
    }
    return fallback;
}

tectonics::SurfaceCut cutCoverForHydrology(HydrologyContext& ctx, RiverWorkspace* ws, size_t cell,
                                           double volume, SedimentLoad& outCoverLoad,
                                           const std::array<double, GrainClassCount>* overrideShares) {
    if (!(volume > 0.0)) return {};
    if (ctx.fabric && cell < ctx.fabric->cells.size() && ctx.fabric->cells[cell].strataCount > 0) {
        std::array<double, 4> fGrains{}, bGrains{};
        const double offsetM = (ws && cell < ws->strataCutOffsetM.size()) ? ws->strataCutOffsetM[cell] : 0.0;
        const auto cut = tectonics::cutCoverProfiled(
            ctx.crust, cell, volume, ctx.grid.area[cell], ctx.fabric->cells[cell], offsetM,
            overrideShares ? nullptr : &fGrains, overrideShares ? nullptr : &bGrains);
        if (ws && cell < ws->strataCutOffsetM.size() && ctx.grid.area[cell] > 0.0)
            ws->strataCutOffsetM[cell] += (cut.felsic + cut.basalt) / ctx.grid.area[cell];
        if (overrideShares) {
            addPartitionedGrain(outCoverLoad.felsic, cut.felsic, *overrideShares);
            addPartitionedGrain(outCoverLoad.basalt, cut.basalt, *overrideShares);
        } else {
            for (size_t c = 0; c < GrainClassCount; ++c) {
                outCoverLoad.felsic[c] += fGrains[c];
                outCoverLoad.basalt[c] += bGrains[c];
            }
        }
        return cut;
    }
    const auto fSh = overrideShares ? *overrideShares : coverGrainSharesAt(ctx, cell, false);
    const auto bSh = overrideShares ? *overrideShares : coverGrainSharesAt(ctx, cell, true);
    const auto cut = tectonics::cutCover(ctx.crust, cell, volume);
    addPartitionedGrain(outCoverLoad.felsic, cut.felsic, fSh);
    addPartitionedGrain(outCoverLoad.basalt, cut.basalt, bSh);
    return cut;
}

void recordSurfaceGrainDeposit(HydrologyContext& ctx, size_t cell, double priorFelsic, double priorBasalt,
                               const SedimentLoad& dep) {
    const size_t n = size_t(ctx.grid.cells);
    const auto updateSpecies = [&](std::vector<std::array<float, 4>>& sharesVec, double priorVol,
                                   const std::array<double, GrainClassCount>& depClasses, bool basalt) {
        const double depSum = depClasses[0] + depClasses[1] + depClasses[2] + depClasses[3];
        if (!(depSum > 0.0)) return;
        if (sharesVec.size() != n) sharesVec.assign(n, {});
        std::array<double, GrainClassCount> vol{};
        if (priorVol > 0.0) {
            const auto prev = coverGrainSharesAt(ctx, cell, basalt);
            for (size_t c = 0; c < GrainClassCount; ++c) vol[c] += priorVol * prev[c];
        }
        for (size_t c = 0; c < GrainClassCount; ++c) vol[c] += depClasses[c];
        const double sum = vol[0] + vol[1] + vol[2] + vol[3];
        if (sum > 0.0) {
            const double inv = 1.0 / sum;
            sharesVec[cell] = {
                float(vol[0] * inv), float(vol[1] * inv), float(vol[2] * inv), float(vol[3] * inv),
            };
        }
    };
    updateSpecies(ctx.crust.surfaceGrainShares, priorFelsic, dep.felsic, false);
    updateSpecies(ctx.crust.basaltSurfaceGrainShares, priorBasalt, dep.basalt, true);
}

void depositRiverLoad(HydrologyContext& ctx, RiverWorkspace& ws, size_t i, int32_t below,
                      const SedimentLoad& laid, std::span<tectonics::SurfaceExchange> exchange) {
    if (depositOpenLakeLoad(ctx, ws, i, laid, exchange)) return;
    tectonics::SurfaceExchange* transfers = exchange.empty() ? nullptr : &exchange[i];
    const grid::IcoGrid& grid = ctx.grid;
    const auto placeLocal = [&](const SedimentLoad& local, double vol) {
        const double f = local.totalFelsic(), b = local.totalBasalt();
        const double priorF = ctx.crust.sediment[i], priorB = ctx.crust.basaltSediment[i];
        ctx.crust.sediment[i] = priorF + f;
        ctx.crust.basaltSediment[i] = priorB + b;
        recordSurfaceGrainDeposit(ctx, i, priorF, priorB, local);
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
        recordSurfaceGrainDeposit(ctx, i, pF, pB, sp);
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += ctx.crust.sediment[i] - pF;
            exchange[i].depositedM3[1] += ctx.crust.basaltSediment[i] - pB;
        }
        ws.depositedLoad[i] += sp;
    }
}

} // namespace derivean::hydrology::detail
