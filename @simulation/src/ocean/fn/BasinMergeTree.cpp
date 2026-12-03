#include "ocean/fn/WaterBasinsInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cassert>
#include <stdexcept>

namespace derivean::ocean {
namespace {

template <class FloorT>
int32_t buildCatchmentsAndTreeImpl(const grid::IcoGrid& grid, std::span<const FloorT> floor,
                                   std::span<const int32_t> ordered, bool isAllFloat,
                                   std::span<const double> marine, std::span<const double> fresh,
                                   BasinWorkspace& ws, core::Workers* workers) {
    const int n = int(ordered.size());
    ws.downhill.resize(size_t(n));
    ws.catchment.resize(size_t(n));
    ws.nodes.clear();

    // Compute steepest-descent neighbor in cache-linear cell order in parallel so the
    // ascending-order catchment scan avoids random neighbor gathers.
    const auto findDownhill = [&](int begin, int end) {
        const FloorT* __restrict floorPtr = floor.data();
        for (int cell = begin; cell < end; ++cell) {
            int32_t best = cell;
            double bestFloor = double(floorPtr[cell]);
            const uint8_t deg = grid.degree[size_t(cell)];
            const auto& nbrs = grid.neighbors[size_t(cell)];
            for (int k = 0; k < deg; ++k) {
                const int32_t nb = nbrs[k];
                const double nbFloor = double(floorPtr[nb]);
                if (nbFloor < bestFloor || (nbFloor == bestFloor && nb < best)) {
                    best = nb;
                    bestFloor = nbFloor;
                }
            }
            ws.downhill[size_t(cell)] = best;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, findDownhill, 512);
    else findDownhill(0, n);

    for (int32_t cell : ordered) {
        const int32_t downhill = ws.downhill[size_t(cell)];
        int32_t b;
        if (downhill == cell) {
            b = int32_t(ws.nodes.size());
            ws.catchment[size_t(cell)] = b;
            ws.nodes.push_back(MergeNode{});
        } else {
            b = ws.catchment[size_t(downhill)];
            ws.catchment[size_t(cell)] = b;
        }
        auto& node = ws.nodes[size_t(b)];
        node.volume += fresh[size_t(cell)];
        node.saltVolume += marine[size_t(cell)];
    }
    const int32_t leafCount = int32_t(ws.nodes.size());
    for (int32_t b = 0; b < leafCount; ++b) ws.nodes[size_t(b)].volume += ws.nodes[size_t(b)].saltVolume;
    if (leafCount <= 1) return leafCount;

    // Filter cross-catchment edges in parallel (preserving ascending edge index order).
    const size_t edgeCount = grid.edges.size();
    constexpr size_t EdgeBlock = 4096;
    const int edgeBlocks = int((edgeCount + EdgeBlock - 1) / EdgeBlock);
    if (ws.crossBlocks.size() != size_t(edgeBlocks)) ws.crossBlocks.resize(size_t(edgeBlocks));
    for (auto& blk : ws.crossBlocks) blk.clear();
    const auto filterEdges = [&](int bBegin, int bEnd) {
        const int32_t* __restrict catchPtr = ws.catchment.data();
        const FloorT* __restrict floorPtr = floor.data();
        for (int b = bBegin; b < bEnd; ++b) {
            auto& out = ws.crossBlocks[size_t(b)];
            const size_t first = size_t(b) * EdgeBlock;
            const size_t last = std::min(first + EdgeBlock, edgeCount);
            for (size_t i = first; i < last; ++i) {
                const auto& edge = grid.edges[i];
                const int32_t left = catchPtr[edge.left], right = catchPtr[edge.right];
                if (left == right) continue;
                out.push_back({left, right, std::max(double(floorPtr[edge.left]), double(floorPtr[edge.right]))});
            }
        }
    };
    if (workers && edgeCount >= 8192 && edgeBlocks > 1) workers->parallelFor(edgeBlocks, filterEdges);
    else filterEdges(0, edgeBlocks);

    size_t crossCount = 0;
    for (const auto& blk : ws.crossBlocks) crossCount += blk.size();
    if (crossCount == 0) return leafCount;

    ws.crossA.resize(crossCount);
    size_t writePos = 0;
    for (const auto& blk : ws.crossBlocks) {
        if (blk.empty()) continue;
        std::copy(blk.begin(), blk.end(), ws.crossA.data() + writePos);
        writePos += blk.size();
    }
    const auto sortedEdges = sortCrossEdges(ws, crossCount, isAllFloat);

    // Kruskal binary merge tree (Barnes et al. 2020/2021): by the MST Cut Property,
    // every lowest-saddle spill and merge follows strictly along the unique MST edges.
    const size_t maxNodes = size_t(leafCount) * 2 - 1;
    ws.nodes.reserve(maxNodes);
    ws.ufParent.resize(maxNodes);
    for (int32_t i = 0; i < leafCount; ++i) ws.ufParent[size_t(i)] = i;
    int32_t* __restrict uf = ws.ufParent.data();
    int32_t mergeCount = 0;
    const int32_t targetMerges = leafCount - 1;
    for (const auto& ce : sortedEdges) {
        const int32_t ru = ufFind(uf, ce.left);
        const int32_t rv = ufFind(uf, ce.right);
        if (ru == rv) continue;
        const int32_t p = leafCount + mergeCount++;
        MergeNode parentNode{};
        parentNode.left = ru;
        parentNode.right = rv;
        parentNode.mergeHeight = ce.height;
        ws.nodes.push_back(parentNode);
        ws.nodes[size_t(ru)].parent = p;
        ws.nodes[size_t(ru)].sillHeight = ce.height;
        ws.nodes[size_t(ru)].spillTargetLeaf = ce.right;
        ws.nodes[size_t(rv)].parent = p;
        ws.nodes[size_t(rv)].sillHeight = ce.height;
        ws.nodes[size_t(rv)].spillTargetLeaf = ce.left;
        uf[ru] = p;
        uf[rv] = p;
        uf[p] = p;
        if (mergeCount == targetMerges) break;
    }

    // Exact O(N + B) two-pointer capacity sweep: both `ordered` and internal nodes
    // [leafCount .. leafCount + mergeCount - 1] are sorted in ascending elevation.
    const size_t totalNodes = ws.nodes.size();
    for (size_t i = 0; i < totalNodes; ++i) uf[i] = int32_t(i);
    ws.compArea.assign(totalNodes, 0.0);
    ws.compLevel.assign(totalNodes, 0.0);
    ws.compCap.assign(totalNodes, 0.0);
    double* __restrict cArea = ws.compArea.data();
    double* __restrict cLevel = ws.compLevel.data();
    double* __restrict cCap = ws.compCap.data();
    const double* __restrict cellArea = grid.area.data();
    const FloorT* __restrict floorPtr = floor.data();
    const int32_t* __restrict catchPtr = ws.catchment.data();

    size_t cellPos = 0;
    for (int32_t m = 0; m < mergeCount; ++m) {
        const int32_t p = leafCount + m;
        auto& pNode = ws.nodes[size_t(p)];
        const double H = pNode.mergeHeight;
        while (cellPos < size_t(n) && double(floorPtr[ordered[cellPos]]) <= H) {
            const int32_t c = ordered[cellPos++];
            const int32_t r = ufFind(uf, catchPtr[c]);
            const double z = double(floorPtr[c]);
            if (cArea[r] > 0.0) cCap[r] += cArea[r] * (z - cLevel[r]);
            cLevel[r] = z;
            cArea[r] += cellArea[c];
        }
        const int32_t L = pNode.left, R = pNode.right;
        if (cArea[L] > 0.0) cCap[L] += cArea[L] * (H - cLevel[L]);
        cLevel[L] = H;
        ws.nodes[size_t(L)].capacity = cCap[L];
        if (cArea[R] > 0.0) cCap[R] += cArea[R] * (H - cLevel[R]);
        cLevel[R] = H;
        ws.nodes[size_t(R)].capacity = cCap[R];
        uf[L] = p;
        uf[R] = p;
        cArea[p] = cArea[L] + cArea[R];
        cCap[p] = cCap[L] + cCap[R];
        cLevel[p] = H;
        pNode.entryCapacity = cCap[p];
    }
    return leafCount;
}

} // namespace

int32_t buildCatchmentsAndTree(const grid::IcoGrid& grid, std::span<const float> floor,
                               std::span<const int32_t> ordered, bool isAllFloat,
                               std::span<const double> marine, std::span<const double> fresh,
                               BasinWorkspace& ws, core::Workers* workers) {
    return buildCatchmentsAndTreeImpl(grid, floor, ordered, isAllFloat, marine, fresh, ws, workers);
}

int32_t buildCatchmentsAndTree(const grid::IcoGrid& grid, std::span<const double> floor,
                               std::span<const int32_t> ordered, bool isAllFloat,
                               std::span<const double> marine, std::span<const double> fresh,
                               BasinWorkspace& ws, core::Workers* workers) {
    return buildCatchmentsAndTreeImpl(grid, floor, ordered, isAllFloat, marine, fresh, ws, workers);
}

void spillBasins(BasinWorkspace& ws, int32_t leafCount) {
    const size_t totalNodes = ws.nodes.size();
    ws.ufParent.resize(totalNodes);
    int32_t* __restrict active = ws.ufParent.data();
    for (size_t i = 0; i < totalNodes; ++i) active[i] = int32_t(i);
    ws.visited.assign(totalNodes, 0);

    const auto outletOf = [&](int32_t id) -> int32_t {
        if (ws.nodes[size_t(id)].parent == NoBasinNode) return NoBasinNode;
        return ufFind(active, ws.nodes[size_t(id)].spillTargetLeaf);
    };

    size_t route = 0;
    for (int32_t seed = 0; seed < leafCount; ++seed) {
        int32_t id = ufFind(active, seed);
        ++route;
        for (;;) {
            if (ws.visited[size_t(id)] == route)
                throw std::logic_error("marine spill revisited a basin without joining");
            ws.visited[size_t(id)] = route;
            auto& basin = ws.nodes[size_t(id)];
            if (basin.volume == 0.0) break;
            const int32_t receiver = outletOf(id);
            if (receiver == NoBasinNode || basin.volume - basin.capacity <= 1.0e-12 * basin.volume) break;
            const double excess = basin.volume - basin.capacity;
            auto& peer = ws.nodes[size_t(receiver)];
            const double received = peer.volume + excess;
            if (received == peer.volume) break;
            const double saltOut = basin.volume > 0.0
                ? std::min(basin.saltVolume, excess * (basin.saltVolume / basin.volume)) : 0.0;
            basin.saltVolume -= saltOut;
            peer.saltVolume += saltOut;
            basin.volume = basin.capacity;
            const int32_t beyond = outletOf(receiver);
            const double room = std::max(0.0, peer.capacity - peer.volume);
            if (beyond == id && received - peer.capacity > 1.0e-12 * received) {
                const int32_t p = basin.parent;
                assert(p != NoBasinNode && peer.parent == p);
                const double surplus = (excess - room) + std::max(0.0, peer.volume - peer.capacity);
                active[id] = p;
                active[receiver] = p;
                auto& merged = ws.nodes[size_t(p)];
                merged.saltVolume = basin.saltVolume + peer.saltVolume;
                merged.volume = merged.entryCapacity + surplus;
                id = p;
                ++route;
            } else {
                peer.volume = beyond != NoBasinNode && excess == room ? peer.capacity : received;
                id = receiver;
            }
        }
    }
}

} // namespace derivean::ocean
