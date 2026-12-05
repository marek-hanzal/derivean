#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "ocean/type/OceanState.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

double reconcileArcSlabWater(const HeatPipesContext& ctx, std::span<const MeltSupply> arrival,
                             double fraction, std::span<const double> preArcWater,
                             const ArcWaterReceipts& receipts, int cellsPerBlock, int blocks,
                             core::Workers* workers, std::vector<double>& arcWaterAbsorbed) {
    // Retain only the dissolved H2O actually carried upward by extracted hydrous arc magma
    // (capped at pre-debited slab water) and return any unpartitioned remainder strictly to
    // its original standing-water stock (remote marine, local marine, or local freshwater).
    const int cells = ctx.grid.cells;
    if (preArcWater.size() != std::size_t(cells)) {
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

    struct ReconcileScratch {
        std::vector<double> bUsed, bRefund, bFresh, bRemote;
        std::vector<int> bLast;
    };
    static thread_local ReconcileScratch tlsStorage;
    auto& tls = tlsStorage;
    tls.bUsed.resize(std::size_t(blocks));
    tls.bRefund.resize(std::size_t(blocks));
    tls.bFresh.resize(std::size_t(blocks));
    tls.bRemote.resize(std::size_t(blocks));
    tls.bLast.resize(std::size_t(blocks));

    const bool hasLocalMarine = !ctx.ocean.marineCellM3.empty();
    const bool hasLocalFresh = !ctx.freshwaterCellM3.empty();
    arcWaterAbsorbed.resize(std::size_t(cells));

    forBlocks([&](int block, int first, int last) {
        double bUsed = 0.0, bRefund = 0.0, bFresh = 0.0, bRemote = 0.0;
        for (int i = first; i < last; ++i) {
            const std::size_t ui = std::size_t(i);
            const double pre = preArcWater[ui];
            if (!(pre > 0.0)) { arcWaterAbsorbed[ui] = 0.0; continue; }
            const double used = (fraction > 0.0 && arrival[ui].magma.volume > 0.0)
                ? std::min(pre, fraction * arrival[ui].arcDissolvedWaterM3) : 0.0;
            arcWaterAbsorbed[ui] = used;
            bUsed += used;
            const double refund = pre - used;
            if (!(refund > 0.0)) continue;
            bRefund += refund;
            if (hasLocalMarine) {
                double rem = refund;
                const double backRemote = std::min(rem, receipts.fromRemoteMarine[ui]);
                rem -= backRemote;
                bRemote += backRemote;
                const double backLocalM = std::min(rem, receipts.fromLocalMarine[ui]);
                rem -= backLocalM;
                if (backLocalM > 0.0) ctx.ocean.marineCellM3[ui] += backLocalM;
                const double backFresh = std::min(rem, receipts.fromFresh[ui]);
                rem -= backFresh;
                if (backFresh > 0.0 && hasLocalFresh) {
                    ctx.freshwaterCellM3[ui] += backFresh;
                    bFresh += backFresh;
                }
                if (rem > 0.0) {
                    if (receipts.totalRemoteDebited > 0.0) bRemote += rem;
                    else ctx.ocean.marineCellM3[ui] += rem;
                }
            }
        }
        tls.bUsed[std::size_t(block)] = bUsed;
        tls.bRefund[std::size_t(block)] = bRefund;
        tls.bFresh[std::size_t(block)] = bFresh;
        tls.bRemote[std::size_t(block)] = bRemote;
    });

    double totalUsed = 0.0, totalRefund = 0.0, totalFreshRefund = 0.0, totalRemoteRefund = 0.0;
    for (int b = 0; b < blocks; ++b) {
        totalUsed += tls.bUsed[std::size_t(b)];
        totalRefund += tls.bRefund[std::size_t(b)];
        totalFreshRefund += tls.bFresh[std::size_t(b)];
        totalRemoteRefund += tls.bRemote[std::size_t(b)];
    }
    if (hasLocalFresh && totalFreshRefund > 0.0) ctx.freshwaterVolume += totalFreshRefund;

    if (hasLocalMarine && totalRemoteRefund > 0.0 && receipts.totalRemoteDebited > 0.0) {
        const double rScale = std::min(1.0, totalRemoteRefund / receipts.totalRemoteDebited);
        forBlocks([&](int block, int first, int last) {
            double bRet = 0.0;
            int bLast = -1;
            for (int j = first; j < last; ++j) {
                const double deb = receipts.remoteMarineDebited[std::size_t(j)];
                if (deb > 0.0) {
                    const double add = deb * rScale;
                    ctx.ocean.marineCellM3[std::size_t(j)] += add;
                    bRet += add;
                    bLast = j;
                }
            }
            tls.bRemote[std::size_t(block)] = bRet;
            tls.bLast[std::size_t(block)] = bLast;
        });
        double returned = 0.0;
        int lastCell = -1;
        for (int b = 0; b < blocks; ++b) {
            returned += tls.bRemote[std::size_t(b)];
            if (tls.bLast[std::size_t(b)] >= 0) lastCell = tls.bLast[std::size_t(b)];
        }
        if (lastCell >= 0) ctx.ocean.marineCellM3[std::size_t(lastCell)] += (totalRemoteRefund - returned);
    }

    ctx.ocean.surfaceWater += totalRefund;
    return totalUsed;
}

} // namespace derivean::magmatism
