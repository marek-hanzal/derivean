#pragma once

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "rheology/fn/LidBlockOps.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::rheology {

inline constexpr int LidItemsPerBlock = 512;
static_assert(LidItemsPerBlock % 4 == 0);

// Use 256-item blocks on authoritative L5 (10,242 cells -> 41 blocks instead of 21) to eliminate the 2:1 tail
// across 16 cores, scaling up to 512-item blocks for larger diagnostic meshes (>16,384 cells).
// Both block sizes are multiples of 4 so AoSoA-4 LidRow4F32 groups never span block boundaries.
inline int lidBlockSize(int items) { return items <= 16384 ? 256 : LidItemsPerBlock; }

inline int lidBlockCount(int items) {
    const int bs = lidBlockSize(items);
    return (items + bs - 1) / bs;
}

template<class Work>
inline void forLidBlocks(int count, core::Workers* workers, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    const auto range = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            const int first = block * bs;
            work(block, first, std::min(first + bs, count));
        }
    };
    if (workers && blocks > 1) workers->parallelFor(blocks, range);
    else range(0, blocks);
}

// Static L2-resident block partition for persistent-team solves (`Workers::runTeam`).
// Keeps identical block indices to `forLidBlocks` for bit-exact block reductions.
template<class Work>
inline void forLidBlocksTeam(int count, int tid, int teamSize, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    const int b0 = (blocks * tid) / teamSize;
    const int b1 = (blocks * (tid + 1)) / teamSize;
    for (int block = b0; block < b1; ++block) {
        const int first = block * bs;
        work(block, first, std::min(first + bs, count));
    }
}

// Cyclic block striding spreads spatially clustered plate boundaries/yielding zones evenly across threads
// while keeping deterministic block indices and L2 cache affinity across Picard passes.
template<class Work>
inline void forLidBlocksTeamCyclic(int count, int tid, int teamSize, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    for (int block = tid; block < blocks; block += teamSize) {
        const int first = block * bs;
        work(block, first, std::min(first + bs, count));
    }
}

// Dynamic work-stealing over fixed 256/512-item blocks for high-variance kernels (e.g. ductile Newton).
// Caller resets `nextBlock` to 0 across a prior barrier; block indices remain identical for bit-exact reductions.
template<class Work>
inline void forLidBlocksTeamDynamic(int count, std::atomic<int>& nextBlock, const Work& work) {
    const int bs = lidBlockSize(count);
    const int blocks = (count + bs - 1) / bs;
    for (;;) {
        const int block = nextBlock.fetch_add(1, std::memory_order_relaxed);
        if (block >= blocks) break;
        const int first = block * bs;
        work(block, first, std::min(first + bs, count));
    }
}

inline void buildLidRows4F32(const grid::IcoGrid& grid, std::span<const Block2x2> diag,
                             std::span<const Block2x2> edges, std::vector<LidRow4F32>& rows4,
                             std::vector<ColBlock2x2F32>& invDiag, core::Workers* workers) {
    const size_t groups = size_t((grid.cells + 3) / 4);
    rows4.resize(groups);
    if (groups > 0 && (grid.cells & 3) != 0) rows4.back() = {};
    invDiag.resize(size_t(grid.cells));
    core::Workers* rowWorkers = grid.cells >= 2048 ? workers : nullptr;
    forLidBlocks(grid.cells, rowWorkers, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            LidRow4F32& grp = rows4[size_t(i >> 2)];
            const int lane = i & 3;
            const Block2x2& d = diag[size_t(i)];
            writeLidRow4Tap(grp, 0, lane, ColBlock2x2F32::fromNormal(d));
            invDiag[size_t(i)] = invertBlockToColF32(d);
            const uint8_t deg = grid.degree[size_t(i)];
            const auto& nbrs = grid.neighbors[size_t(i)];
            const auto& cEdges = grid.cellEdges[size_t(i)];
            for (int k = 0; k < deg; ++k) {
                const int j = nbrs[k];
                const Block2x2& e = edges[size_t(cEdges[k])];
                writeLidRow4Tap(grp, k + 1, lane,
                                (i < j) ? ColBlock2x2F32::fromNormal(e) : ColBlock2x2F32::fromTransposed(e));
            }
            for (int k = deg; k < 6; ++k) zeroLidRow4Tap(grp, k + 1, lane);
        }
    });
}

} // namespace derivean::rheology
