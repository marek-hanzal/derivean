#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/type/OceanState.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

double absorbArcSlabWater(const HeatPipesContext& ctx, std::span<const tectonics::ArcSupply> arc,
                          int cellsPerBlock, int blocks, core::Workers* workers,
                          std::vector<double>& preArcWater, ArcWaterReceipts& receipts) {
    // Fund slab-dehydrated arc water from standing surface water BEFORE computing hydrous
    // arc melt (Katz et al. 2003; Grove et al. 2012; Syracuse & Abers 2006) so no hydrous
    // wedge melt is ever produced from unfunded water. Local standing water is debited first;
    // emergent subaerial arcs whose prior-step slab water drained to the sea reclaim from
    // marineCellM3 while recording exact per-origin receipts for post-melt reconciliation.
    const int cells = ctx.grid.cells;
    receipts.totalRemoteDebited = 0.0;
    if (!(ctx.ocean.surfaceWater > 0.0) || arc.size() != std::size_t(cells)) {
        preArcWater.clear();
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
        std::vector<double> arcShortfall, bA, bB, bC;
        std::vector<int> bIdx;
    };
    static thread_local ArcWaterScratch tlsStorage;
    auto& tls = tlsStorage;
    tls.bA.resize(std::size_t(blocks)); tls.bB.resize(std::size_t(blocks));
    tls.bC.resize(std::size_t(blocks)); tls.bIdx.resize(std::size_t(blocks));

    forBlocks([&](int block, int first, int last) {
        double sum = 0.0;
        for (int i = first; i < last; ++i)
            if (arc[std::size_t(i)].water > 0.0) sum += arc[std::size_t(i)].water;
        tls.bA[std::size_t(block)] = sum;
    });
    double totalArcWant = 0.0;
    for (int b = 0; b < blocks; ++b) totalArcWant += tls.bA[std::size_t(b)];
    if (!(totalArcWant > 0.0)) { preArcWater.clear(); return 0.0; }

    const bool hasLocalMarine = !ctx.ocean.marineCellM3.empty();
    const bool hasLocalFresh = !ctx.freshwaterCellM3.empty();
    preArcWater.resize(std::size_t(cells));
    if (hasLocalMarine) {
        tls.arcShortfall.resize(std::size_t(cells)); receipts.fromFresh.resize(std::size_t(cells));
        receipts.fromLocalMarine.resize(std::size_t(cells)); receipts.fromRemoteMarine.resize(std::size_t(cells));
    }

    double totalAbsorbed = 0.0, totalShortfall = 0.0;
    double availSurface = ctx.ocean.surfaceWater;

    if (totalArcWant <= availSurface) {
        forBlocks([&](int block, int first, int last) {
            double bTaken = 0.0, bShort = 0.0, bFresh = 0.0;
            for (int i = first; i < last; ++i) {
                const std::size_t ui = std::size_t(i);
                preArcWater[ui] = 0.0;
                if (hasLocalMarine) {
                    tls.arcShortfall[ui] = 0.0;
                    receipts.fromFresh[ui] = 0.0;
                    receipts.fromLocalMarine[ui] = 0.0;
                    receipts.fromRemoteMarine[ui] = 0.0;
                }
                const double want = arc[ui].water;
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
                            receipts.fromFresh[ui] = fromFresh;
                            bFresh += fromFresh;
                        }
                        if (fromMarine > 0.0) {
                            ctx.ocean.marineCellM3[ui] -= fromMarine;
                            receipts.fromLocalMarine[ui] = fromMarine;
                        }
                    }
                    const double miss = want - taken;
                    if (miss > 0.0) { tls.arcShortfall[ui] = miss; bShort += miss; }
                }
                if (taken > 0.0) { preArcWater[ui] = taken; bTaken += taken; }
            }
            tls.bA[std::size_t(block)] = bTaken;
            tls.bB[std::size_t(block)] = bShort;
            tls.bC[std::size_t(block)] = bFresh;
        });
        double totalFresh = 0.0;
        for (int b = 0; b < blocks; ++b) {
            totalAbsorbed += tls.bA[std::size_t(b)];
            totalShortfall += tls.bB[std::size_t(b)];
            totalFresh += tls.bC[std::size_t(b)];
        }
        if (hasLocalFresh && totalFresh > 0.0)
            ctx.freshwaterVolume = std::max(0.0, ctx.freshwaterVolume - totalFresh);
        availSurface = std::max(0.0, availSurface - totalAbsorbed);
    } else {
        std::fill(preArcWater.begin(), preArcWater.end(), 0.0);
        if (hasLocalMarine) {
            std::fill(tls.arcShortfall.begin(), tls.arcShortfall.end(), 0.0);
            std::fill(receipts.fromFresh.begin(), receipts.fromFresh.end(), 0.0);
            std::fill(receipts.fromLocalMarine.begin(), receipts.fromLocalMarine.end(), 0.0);
            std::fill(receipts.fromRemoteMarine.begin(), receipts.fromRemoteMarine.end(), 0.0);
        }
        for (int i = 0; i < cells; ++i) {
            const std::size_t ui = std::size_t(i);
            const double want = arc[ui].water;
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
                        receipts.fromFresh[ui] = fromFresh;
                        ctx.freshwaterVolume = std::max(0.0, ctx.freshwaterVolume - fromFresh);
                    }
                    if (fromMarine > 0.0) {
                        ctx.ocean.marineCellM3[ui] -= fromMarine;
                        receipts.fromLocalMarine[ui] = fromMarine;
                    }
                }
                const double miss = cappedWant - taken;
                if (miss > 0.0) { tls.arcShortfall[ui] = miss; totalShortfall += miss; }
            }
            if (taken > 0.0) { preArcWater[ui] = taken; availSurface -= taken; totalAbsorbed += taken; }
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
            receipts.remoteMarineDebited.assign(std::size_t(cells), 0.0);
            const double marineScale = reclaim / totalMarine;
            forBlocks([&](int block, int first, int last) {
                double bDeb = 0.0;
                for (int j = first; j < last; ++j) {
                    if (j == largestCell) continue;
                    const double m = ctx.ocean.marineCellM3[std::size_t(j)];
                    if (m > 0.0) {
                        const double cut = std::min(m, m * marineScale);
                        ctx.ocean.marineCellM3[std::size_t(j)] -= cut;
                        receipts.remoteMarineDebited[std::size_t(j)] = cut;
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
            receipts.remoteMarineDebited[std::size_t(largestCell)] = lastCut;
            debited += lastCut;
            receipts.totalRemoteDebited = debited;
            if (debited > 0.0) {
                const double creditScale = debited / totalShortfall;
                forBlocks([&](int block, int first, int last) {
                    double bCred = 0.0;
                    int bLast = -1;
                    for (int i = first; i < last; ++i) {
                        const double miss = tls.arcShortfall[std::size_t(i)];
                        if (miss > 0.0) {
                            const double add = miss * creditScale;
                            preArcWater[std::size_t(i)] += add;
                            receipts.fromRemoteMarine[std::size_t(i)] += add;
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
                if (lastArc >= 0) {
                    preArcWater[std::size_t(lastArc)] += (debited - credited);
                    receipts.fromRemoteMarine[std::size_t(lastArc)] += (debited - credited);
                }
                totalAbsorbed += debited;
            }
        }
    }
    ctx.ocean.surfaceWater -= totalAbsorbed;
    return totalAbsorbed;
}

} // namespace derivean::magmatism
