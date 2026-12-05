#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/type/OceanState.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

double absorbArcSlabWater(const HeatPipesContext& ctx, std::span<const MeltSupply> arrival,
                          double fraction, double totalArcWant, int cellsPerBlock, int blocks,
                          core::Workers* workers, std::vector<double>& arcWaterAbsorbed) {
    // Route slab-released arc water directly into ascending hydrous arc magmas
    // (Grove et al. 2012; Syracuse & Abers 2006) rather than bypassing them straight
    // to surfaceWater. Debit local standing water first; for emergent subaerial arcs
    // whose previous-step slab water ran off into the ocean during basin settling,
    // reclaim conservatively from marineCellM3 so both submarine and Andean arcs
    // receive their actual slab-supplied water while keeping surfaceWater exact.
    const int cells = ctx.grid.cells;
    if (!(ctx.ocean.surfaceWater > 0.0) || !(fraction > 0.0) || !(totalArcWant > 0.0)) {
        arcWaterAbsorbed.clear();
        return 0.0;
    }

    const auto forBlocks = [&](const auto& work) {
        const auto range = [&](int begin, int end) {
            for (int block = begin; block < end; ++block) {
                const int first = block * cellsPerBlock;
                work(block, first, std::min(first + cellsPerBlock, cells));
            }
        };
        if (workers && blocks > 1) workers->parallelFor(blocks, range);
        else range(0, blocks);
    };

    struct ArcWaterScratch {
        std::vector<double> arcShortfall;
        std::vector<double> bA, bB, bC;
        std::vector<int> bIdx;
    };
    static thread_local ArcWaterScratch tlsStorage;
    auto& tls = tlsStorage;

    const bool hasLocalMarine = !ctx.ocean.marineCellM3.empty();
    const bool hasLocalFresh = !ctx.freshwaterCellM3.empty();
    arcWaterAbsorbed.resize(std::size_t(cells));
    if (hasLocalMarine) tls.arcShortfall.resize(std::size_t(cells));
    tls.bA.resize(std::size_t(blocks));
    tls.bB.resize(std::size_t(blocks));
    tls.bC.resize(std::size_t(blocks));
    tls.bIdx.resize(std::size_t(blocks));

    double totalArcWaterAbsorbed = 0.0;
    double totalShortfall = 0.0;
    double availSurface = ctx.ocean.surfaceWater;

    if (fraction * totalArcWant <= availSurface) {
        forBlocks([&](int block, int first, int last) {
            double bTaken = 0.0, bShort = 0.0, bFresh = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t ui = std::size_t(i);
                arcWaterAbsorbed[ui] = 0.0;
                if (hasLocalMarine) tls.arcShortfall[ui] = 0.0;
                const double want = fraction * arrival[ui].arcDissolvedWaterM3;
                if (!(want > 0.0)) continue;
                double taken = want;
                if (hasLocalMarine) {
                    const double localMarine = ctx.ocean.marineCellM3[ui];
                    const double localFresh = hasLocalFresh ? ctx.freshwaterCellM3[ui] : 0.0;
                    taken = std::min(taken, localMarine + localFresh);
                    if (taken > 0.0) {
                        const double fromFresh = std::min(taken, localFresh);
                        const double fromMarine = std::min(localMarine, taken - fromFresh);
                        taken = fromFresh + fromMarine;
                        if (fromFresh > 0.0) {
                            ctx.freshwaterCellM3[ui] -= fromFresh;
                            bFresh += fromFresh;
                        }
                        if (fromMarine > 0.0) ctx.ocean.marineCellM3[ui] -= fromMarine;
                    }
                    const double miss = want - taken;
                    if (miss > 0.0) {
                        tls.arcShortfall[ui] = miss;
                        bShort += miss;
                    }
                }
                if (taken > 0.0) {
                    arcWaterAbsorbed[ui] = taken;
                    bTaken += taken;
                }
            }
            tls.bA[std::size_t(block)] = bTaken;
            tls.bB[std::size_t(block)] = bShort;
            tls.bC[std::size_t(block)] = bFresh;
        });
        double totalFresh = 0.0;
        for (int b = 0; b < blocks; ++b) {
            totalArcWaterAbsorbed += tls.bA[std::size_t(b)];
            totalShortfall += tls.bB[std::size_t(b)];
            totalFresh += tls.bC[std::size_t(b)];
        }
        if (hasLocalFresh && totalFresh > 0.0)
            ctx.freshwaterVolume = std::max(0.0, ctx.freshwaterVolume - totalFresh);
        availSurface = std::max(0.0, availSurface - totalArcWaterAbsorbed);
    } else {
        std::fill(arcWaterAbsorbed.begin(), arcWaterAbsorbed.end(), 0.0);
        if (hasLocalMarine) std::fill(tls.arcShortfall.begin(), tls.arcShortfall.end(), 0.0);
        for (int i = 0; i < cells; ++i) {
            const std::size_t ui = std::size_t(i);
            const double want = fraction * arrival[ui].arcDissolvedWaterM3;
            if (!(want > 0.0) || !(availSurface > 0.0)) continue;
            const double cappedWant = std::min(want, availSurface);
            double taken = cappedWant;
            if (hasLocalMarine) {
                const double localMarine = ctx.ocean.marineCellM3[ui];
                const double localFresh = hasLocalFresh ? ctx.freshwaterCellM3[ui] : 0.0;
                taken = std::min(taken, localMarine + localFresh);
                if (taken > 0.0) {
                    const double fromFresh = std::min(taken, localFresh);
                    const double fromMarine = std::min(localMarine, taken - fromFresh);
                    taken = fromFresh + fromMarine;
                    if (fromFresh > 0.0) {
                        ctx.freshwaterCellM3[ui] -= fromFresh;
                        ctx.freshwaterVolume = std::max(0.0, ctx.freshwaterVolume - fromFresh);
                    }
                    if (fromMarine > 0.0) ctx.ocean.marineCellM3[ui] -= fromMarine;
                }
                const double miss = cappedWant - taken;
                if (miss > 0.0) {
                    tls.arcShortfall[ui] = miss;
                    totalShortfall += miss;
                }
            }
            if (taken > 0.0) {
                arcWaterAbsorbed[ui] = taken;
                availSurface -= taken;
                totalArcWaterAbsorbed += taken;
            }
        }
    }

    if (hasLocalMarine && totalShortfall > 0.0 && availSurface > 0.0) {
        forBlocks([&](int block, int first, int last) {
            double bMarine = 0.0, bMaxVal = 0.0;
            int bMaxCell = -1;
            for (int j = first; j < last; ++j) {
                const double m = ctx.ocean.marineCellM3[std::size_t(j)];
                if (m > 0.0) {
                    bMarine += m;
                    if (m > bMaxVal) { bMaxVal = m; bMaxCell = j; }
                }
            }
            tls.bA[std::size_t(block)] = bMarine;
            tls.bB[std::size_t(block)] = bMaxVal;
            tls.bIdx[std::size_t(block)] = bMaxCell;
        });
        double totalMarine = 0.0, largestMarine = 0.0;
        int largestCell = -1;
        for (int b = 0; b < blocks; ++b) {
            totalMarine += tls.bA[std::size_t(b)];
            if (tls.bB[std::size_t(b)] > largestMarine) {
                largestMarine = tls.bB[std::size_t(b)];
                largestCell = tls.bIdx[std::size_t(b)];
            }
        }
        const double reclaim = std::min({totalShortfall, availSurface, totalMarine});
        if (reclaim > 0.0 && largestCell >= 0) {
            const double marineScale = reclaim / totalMarine;
            forBlocks([&](int block, int first, int last) {
                double bDeb = 0.0;
                for (int j = first; j < last; ++j) {
                    if (j == largestCell) continue;
                    const double m = ctx.ocean.marineCellM3[std::size_t(j)];
                    if (m > 0.0) {
                        const double cut = std::min(m, m * marineScale);
                        ctx.ocean.marineCellM3[std::size_t(j)] -= cut;
                        bDeb += cut;
                    }
                }
                tls.bA[std::size_t(block)] = bDeb;
            });
            double debited = 0.0;
            for (int b = 0; b < blocks; ++b) debited += tls.bA[std::size_t(b)];
            const double lastCut = std::min(ctx.ocean.marineCellM3[std::size_t(largestCell)],
                                            std::max(0.0, reclaim - debited));
            ctx.ocean.marineCellM3[std::size_t(largestCell)] -= lastCut;
            debited += lastCut;
            if (debited > 0.0) {
                const double creditScale = debited / totalShortfall;
                forBlocks([&](int block, int first, int last) {
                    double bCred = 0.0;
                    int bLast = -1;
                    for (int i = first; i < last; ++i) {
                        const double miss = tls.arcShortfall[std::size_t(i)];
                        if (miss > 0.0) {
                            const double add = miss * creditScale;
                            arcWaterAbsorbed[std::size_t(i)] += add;
                            bCred += add;
                            bLast = i;
                        }
                    }
                    tls.bA[std::size_t(block)] = bCred;
                    tls.bIdx[std::size_t(block)] = bLast;
                });
                double credited = 0.0;
                int lastArc = -1;
                for (int b = 0; b < blocks; ++b) {
                    credited += tls.bA[std::size_t(b)];
                    if (tls.bIdx[std::size_t(b)] >= 0) lastArc = tls.bIdx[std::size_t(b)];
                }
                if (lastArc >= 0) arcWaterAbsorbed[std::size_t(lastArc)] += (debited - credited);
                totalArcWaterAbsorbed += debited;
            }
        }
    }
    ctx.ocean.surfaceWater -= totalArcWaterAbsorbed;
    return totalArcWaterAbsorbed;
}

} // namespace derivean::magmatism
