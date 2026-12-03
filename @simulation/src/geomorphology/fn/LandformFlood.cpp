#include "geomorphology/fn/LandformFlowInternal.hpp"

#include "grid/type/DetailGrid.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>

namespace derivean::geomorphology::detail {

FlowGraph& sharedFlowGraph() {
    static thread_local FlowGraph tlsGraph;
    return tlsGraph;
}

// Deterministic Priority-Flood depression filling and shortest-path breaching
// (Barnes, Lehman & Mulla 2014, Algorithm 2; credits/landscape.md) seeded from
// all submerged marine and L5 endorheic-lake outlets, tie-broken by vertex index.
void runPriorityFlood(FlowGraph& graph, const grid::DetailGrid& grid, std::span<const LandformColumn> column) {
    const int n = int(column.size());
    using Entry = std::pair<double, int32_t>;
    auto& heap = graph.heap;
    auto& pitQueue = graph.pitQueue;
    auto& visited = graph.visited;
    auto& filled = graph.filled;
    auto& spillDown = graph.spillDown;
    auto& spillSlot = graph.spillSlot;
    auto& spillOutlet = graph.spillOutlet;
    auto& pfOrder = graph.pfOrder;
    const auto& z = graph.elevation;
    const auto& drains = graph.drains;

    visited.assign(size_t(n), 0);
    filled.assign(size_t(n), 0.0);
    spillDown.assign(size_t(n), -1);
    spillSlot.assign(size_t(n), -1);
    spillOutlet.assign(size_t(n), -1);
    pfOrder.clear();
    if (pfOrder.capacity() < size_t(n)) pfOrder.reserve(size_t(n));
    heap.clear();
    pitQueue.clear();

    // 4-ary min-heap on (filledElevation, vertexIndex) for deterministic pop order.
    const auto heapPush = [&](Entry item) {
        size_t i = heap.size();
        heap.push_back(item);
        while (i > 0) {
            const size_t p = (i - 1) >> 2;
            if (!(item < heap[p])) break;
            heap[i] = heap[p];
            i = p;
        }
        heap[i] = item;
    };
    const auto heapPop = [&]() -> Entry {
        const Entry top = heap[0];
        const Entry last = heap.back();
        heap.pop_back();
        const size_t sz = heap.size();
        if (sz > 0) {
            size_t i = 0;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < last)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = last;
        }
        return top;
    };
    const auto heapBuild = [&]() {
        const size_t sz = heap.size();
        if (sz <= 1) return;
        for (size_t start = ((sz - 2) >> 2) + 1; start-- > 0;) {
            const Entry item = heap[start];
            size_t i = start;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < item)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = item;
        }
    };

    for (int32_t i = 0; i < n; ++i) {
        if (!column[size_t(i)].submerged) continue;
        visited[size_t(i)] = 1;
        const double zi = double(z[size_t(i)]);
        filled[size_t(i)] = zi;
        spillOutlet[size_t(i)] = i;
        for (int32_t j : grid.neighbors[size_t(i)]) {
            if (j < 0) break;
            if (drains[size_t(j)]) {
                heap.push_back({zi, i});
                break;
            }
        }
    }
    heapBuild();

    const auto drainQueues = [&]() {
        size_t pitHead = 0;
        while (pitHead < pitQueue.size() || !heap.empty()) {
            const int32_t c = pitHead < pitQueue.size() ? pitQueue[pitHead++] : heapPop().second;
            pfOrder.push_back(c);
            const double fc = filled[size_t(c)];
            const int32_t outlet = spillOutlet[size_t(c)];
            for (int32_t j : grid.neighbors[size_t(c)]) {
                if (j < 0) break;
                if (visited[size_t(j)] || !drains[size_t(j)]) continue;
                visited[size_t(j)] = 1;
                spillDown[size_t(j)] = c;
                spillOutlet[size_t(j)] = outlet;
                const auto& jNbrs = grid.neighbors[size_t(j)];
                for (size_t s = 0; s < jNbrs.size(); ++s) {
                    if (jNbrs[s] == c) {
                        spillSlot[size_t(j)] = int8_t(s);
                        break;
                    }
                }
                const double zj = double(z[size_t(j)]);
                if (zj <= fc) {
                    filled[size_t(j)] = fc;
                    pitQueue.push_back(j);
                } else {
                    filled[size_t(j)] = zj;
                    heapPush({zj, j});
                }
            }
        }
        pitQueue.clear();
    };

    drainQueues();

    // Fallback for dry planets or magma-isolated solid islands with no submerged boundary:
    // anchor each remaining component at its lowest vertex (tie-broken by index).
    for (;;) {
        int32_t seed = -1;
        double bestZ = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            if (!drains[size_t(i)] || visited[size_t(i)]) continue;
            const double zi = double(z[size_t(i)]);
            if (seed < 0 || zi < bestZ) {
                seed = i;
                bestZ = zi;
            }
        }
        if (seed < 0) break;
        visited[size_t(seed)] = 1;
        filled[size_t(seed)] = bestZ;
        heapPush({bestZ, seed});
        drainQueues();
    }
}

} // namespace derivean::geomorphology::detail
