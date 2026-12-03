// Closed-basin descent, Kruskal merge-tree Fill-Spill-Merge and terrace geometry (680 lines).
// Barnes, Callaghan & Wickert (2020, 2021) and Kruskal (1956), docs/credits/landscape.md.
// Builds the depression hierarchy via stable LSD radix-sorted Kruskal MST merges,
// an O(N + B) two-pointer capacity sweep, and O(B) active-tree Fill-Spill-Merge routing.
#include "sphere/fn/SphereWaterBasins.hpp"

#include "core/service/Workers.hpp"
#include "profile/fn/StepProfile.hpp"
#include "grid/type/IcoGrid.hpp"
#include "planet/type/Planet.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace derivean::sim {
namespace {

constexpr int32_t None = -1;

inline uint32_t floatToOrderKey(float v) {
    uint32_t u = std::bit_cast<uint32_t>(v);
    if (u == 0x80000000u) u = 0; // canonicalize -0.0f == +0.0f
    return (u & 0x80000000u) ? ~u : (u | 0x80000000u);
}

inline uint64_t doubleToOrderKey(double v) {
    uint64_t u = std::bit_cast<uint64_t>(v);
    if (u == 0x8000000000000000ULL) u = 0; // canonicalize -0.0 == +0.0
    return (u & 0x8000000000000000ULL) ? ~u : (u | 0x8000000000000000ULL);
}

// Node in the Kruskal binary merge tree (leaves 0..B-1 are local-minimum catchments,
// internal nodes B..2B-2 are saddle merges ordered by non-decreasing mergeHeight).
struct MergeNode {
    int32_t parent = None;
    int32_t left = None;
    int32_t right = None;
    int32_t spillTargetLeaf = None; // leaf catchment across parent's MST saddle
    double mergeHeight{};           // internal node's own saddle height
    double sillHeight{};            // parent's saddle height (upper fill limit of this node)
    double entryCapacity{};         // combined capacity of left + right at mergeHeight
    double capacity{};              // total volume capacity of this node up to sillHeight
    double volume{};                // liquid volume (m^3)
    double saltVolume{};            // conserved saline water volume (m^3)
};

struct Surface {
    int32_t lowest = None;
    double level = ocean::DryWaterLevel;
    double area{};
    double remaining{};
    double saltRemaining{};
    double saltFraction{};
    bool marineDominated{};
    bool settled{};
};

struct CrossEdge {
    int32_t left{};
    int32_t right{};
    double height{};
};

struct BasinWorkspace {
    std::vector<uint32_t> fKeysA, fKeysB;
    std::vector<uint64_t> keysA, keysB;
    std::vector<int32_t> idxA, idxB;
    std::vector<int32_t> downhill;
    std::vector<int32_t> catchment;
    std::vector<MergeNode> nodes;
    std::vector<int32_t> ufParent;
    std::vector<double> compArea, compLevel, compCap;
    std::vector<std::vector<CrossEdge>> crossBlocks;
    std::vector<CrossEdge> crossA, crossB;
    std::vector<uint32_t> edgeFKeysA, edgeFKeysB;
    std::vector<uint64_t> edgeDKeysA, edgeDKeysB;
    std::vector<size_t> visited;
    std::vector<Surface> surface;
};

BasinWorkspace& basinWorkspace() {
    static thread_local BasinWorkspace ws;
    return ws;
}

inline int32_t ufFind(int32_t* __restrict parent, int32_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

template <class FloorT>
std::span<const int32_t> sortCellsByFloor(std::span<const FloorT> floor, BasinWorkspace& ws, bool& isAllFloat) {
    const size_t cells = floor.size();
    ws.idxA.resize(cells);
    ws.idxB.resize(cells);
    isAllFloat = true;
    if (cells == 0) return {ws.idxA.data(), 0};

    ws.fKeysA.resize(cells);
    uint32_t c0[2048]{}, c1[2048]{}, c2[1024]{};
    if constexpr (std::is_same_v<FloorT, float>) {
        for (size_t i = 0; i < cells; ++i) {
            const uint32_t k = floatToOrderKey(floor[i]);
            ws.fKeysA[i] = k;
            ws.idxA[i] = int32_t(i);
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
    } else {
        constexpr double MaxFloat = double(std::numeric_limits<float>::max());
        for (size_t i = 0; i < cells; ++i) {
            const double v = floor[i];
            if (!(v >= -MaxFloat && v <= MaxFloat)) {
                isAllFloat = false;
                break;
            }
            const float f = float(v);
            if (double(f) != v) {
                isAllFloat = false;
                break;
            }
            const uint32_t k = floatToOrderKey(f);
            ws.fKeysA[i] = k;
            ws.idxA[i] = int32_t(i);
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
    }
    if (isAllFloat) {
        ws.fKeysB.resize(cells);
        uint32_t* srcK = ws.fKeysA.data();
        uint32_t* dstK = ws.fKeysB.data();
        int32_t* srcI = ws.idxA.data();
        int32_t* dstI = ws.idxB.data();
        const uint32_t firstK = srcK[0];
        auto runPass = [&](uint32_t* counts, int buckets, int shift, uint32_t mask) {
            if (counts[(firstK >> shift) & mask] == uint32_t(cells)) return;
            uint32_t off = 0;
            for (int b = 0; b < buckets; ++b) {
                const uint32_t c = counts[b];
                counts[b] = off;
                off += c;
            }
            for (size_t i = 0; i < cells; ++i) {
                const uint32_t k = srcK[i];
                const uint32_t pos = counts[(k >> shift) & mask]++;
                dstK[pos] = k;
                dstI[pos] = srcI[i];
            }
            std::swap(srcK, dstK);
            std::swap(srcI, dstI);
        };
        runPass(c0, 2048, 0, 0x7FFu);
        runPass(c1, 2048, 11, 0x7FFu);
        runPass(c2, 1024, 22, 0x3FFu);
        return {srcI, cells};
    }

    ws.keysA.resize(cells);
    ws.keysB.resize(cells);
    uint32_t counts[8][256]{};
    for (size_t i = 0; i < cells; ++i) {
        const uint64_t k = doubleToOrderKey(double(floor[i]));
        ws.keysA[i] = k;
        ws.idxA[i] = int32_t(i);
        ++counts[0][k & 0xFFu];
        ++counts[1][(k >> 8) & 0xFFu];
        ++counts[2][(k >> 16) & 0xFFu];
        ++counts[3][(k >> 24) & 0xFFu];
        ++counts[4][(k >> 32) & 0xFFu];
        ++counts[5][(k >> 40) & 0xFFu];
        ++counts[6][(k >> 48) & 0xFFu];
        ++counts[7][(k >> 56) & 0xFFu];
    }

    uint64_t* srcKeys = ws.keysA.data();
    uint64_t* dstKeys = ws.keysB.data();
    int32_t* srcIdx = ws.idxA.data();
    int32_t* dstIdx = ws.idxB.data();
    const uint64_t firstKey = srcKeys[0];

    for (int byte = 0; byte < 8; ++byte) {
        const int shift = byte * 8;
        if (counts[byte][(firstKey >> shift) & 0xFFu] == uint32_t(cells)) continue;
        uint32_t offset = 0;
        for (int b = 0; b < 256; ++b) {
            const uint32_t c = counts[byte][b];
            counts[byte][b] = offset;
            offset += c;
        }
        for (size_t i = 0; i < cells; ++i) {
            const uint64_t k = srcKeys[i];
            const uint32_t pos = counts[byte][(k >> shift) & 0xFFu]++;
            dstKeys[pos] = k;
            dstIdx[pos] = srcIdx[i];
        }
        std::swap(srcKeys, dstKeys);
        std::swap(srcIdx, dstIdx);
    }
    return {srcIdx, cells};
}

// Stable LSD radix sort of cross-catchment edges by height; input order is strictly
// ascending grid edge index so ties break deterministically by lowest edge index.
std::span<const CrossEdge> sortCrossEdges(BasinWorkspace& ws, size_t count, bool isAllFloat) {
    if (count <= 1) return {ws.crossA.data(), count};
    ws.crossB.resize(count);
    if (isAllFloat) {
        ws.edgeFKeysA.resize(count);
        ws.edgeFKeysB.resize(count);
        uint32_t c0[2048]{}, c1[2048]{}, c2[1024]{};
        for (size_t i = 0; i < count; ++i) {
            const uint32_t k = floatToOrderKey(float(ws.crossA[i].height));
            ws.edgeFKeysA[i] = k;
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
        uint32_t* srcK = ws.edgeFKeysA.data();
        uint32_t* dstK = ws.edgeFKeysB.data();
        CrossEdge* srcE = ws.crossA.data();
        CrossEdge* dstE = ws.crossB.data();
        const uint32_t firstK = srcK[0];
        auto runPass = [&](uint32_t* counts, int buckets, int shift, uint32_t mask) {
            if (counts[(firstK >> shift) & mask] == uint32_t(count)) return;
            uint32_t off = 0;
            for (int b = 0; b < buckets; ++b) {
                const uint32_t c = counts[b];
                counts[b] = off;
                off += c;
            }
            for (size_t i = 0; i < count; ++i) {
                const uint32_t k = srcK[i];
                const uint32_t pos = counts[(k >> shift) & mask]++;
                dstK[pos] = k;
                dstE[pos] = srcE[i];
            }
            std::swap(srcK, dstK);
            std::swap(srcE, dstE);
        };
        runPass(c0, 2048, 0, 0x7FFu);
        runPass(c1, 2048, 11, 0x7FFu);
        runPass(c2, 1024, 22, 0x3FFu);
        return {srcE, count};
    }

    ws.edgeDKeysA.resize(count);
    ws.edgeDKeysB.resize(count);
    uint32_t counts[8][256]{};
    for (size_t i = 0; i < count; ++i) {
        const uint64_t k = doubleToOrderKey(ws.crossA[i].height);
        ws.edgeDKeysA[i] = k;
        ++counts[0][k & 0xFFu];
        ++counts[1][(k >> 8) & 0xFFu];
        ++counts[2][(k >> 16) & 0xFFu];
        ++counts[3][(k >> 24) & 0xFFu];
        ++counts[4][(k >> 32) & 0xFFu];
        ++counts[5][(k >> 40) & 0xFFu];
        ++counts[6][(k >> 48) & 0xFFu];
        ++counts[7][(k >> 56) & 0xFFu];
    }
    uint64_t* srcK = ws.edgeDKeysA.data();
    uint64_t* dstK = ws.edgeDKeysB.data();
    CrossEdge* srcE = ws.crossA.data();
    CrossEdge* dstE = ws.crossB.data();
    const uint64_t firstK = srcK[0];
    for (int byte = 0; byte < 8; ++byte) {
        const int shift = byte * 8;
        if (counts[byte][(firstK >> shift) & 0xFFu] == uint32_t(count)) continue;
        uint32_t offset = 0;
        for (int b = 0; b < 256; ++b) {
            const uint32_t c = counts[byte][b];
            counts[byte][b] = offset;
            offset += c;
        }
        for (size_t i = 0; i < count; ++i) {
            const uint64_t k = srcK[i];
            const uint32_t pos = counts[byte][(k >> shift) & 0xFFu]++;
            dstK[pos] = k;
            dstE[pos] = srcE[i];
        }
        std::swap(srcK, dstK);
        std::swap(srcE, dstE);
    }
    return {srcE, count};
}

template <class FloorT>
int32_t buildCatchmentsAndTree(const grid::IcoGrid& grid, std::span<const FloorT> floor,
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
    for (int32_t b = 0; b < leafCount; ++b) {
        auto& node = ws.nodes[size_t(b)];
        node.volume += node.saltVolume;
    }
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
                const double height = std::max(double(floorPtr[edge.left]), double(floorPtr[edge.right]));
                out.push_back({left, right, height});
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
        const int32_t L = pNode.left;
        const int32_t R = pNode.right;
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

void spillBasins(BasinWorkspace& ws, int32_t leafCount) {
    const size_t totalNodes = ws.nodes.size();
    ws.ufParent.resize(totalNodes);
    int32_t* __restrict active = ws.ufParent.data();
    for (size_t i = 0; i < totalNodes; ++i) active[i] = int32_t(i);
    ws.visited.assign(totalNodes, 0);

    const auto outletOf = [&](int32_t id) -> int32_t {
        if (ws.nodes[size_t(id)].parent == None) return None;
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
            if (receiver == None || basin.volume - basin.capacity <= 1.0e-12 * basin.volume) break;
            const double excess = basin.volume - basin.capacity;
            auto& peer = ws.nodes[size_t(receiver)];
            const double received = peer.volume + excess;
            if (received == peer.volume) break;
            const double saltOut = basin.volume > 0.0
                ? std::min(basin.saltVolume, excess * (basin.saltVolume / basin.volume))
                : 0.0;
            basin.saltVolume -= saltOut;
            peer.saltVolume += saltOut;
            basin.volume = basin.capacity;
            const int32_t beyond = outletOf(receiver);
            const double room = std::max(0.0, peer.capacity - peer.volume);
            if (beyond == id && received - peer.capacity > 1.0e-12 * received) {
                const int32_t p = basin.parent;
                assert(p != None && peer.parent == p);
                const double surplus = (excess - room) + std::max(0.0, peer.volume - peer.capacity);
                active[id] = p;
                active[receiver] = p;
                auto& merged = ws.nodes[size_t(p)];
                merged.saltVolume = basin.saltVolume + peer.saltVolume;
                merged.volume = merged.entryCapacity + surplus;
                id = p;
                ++route;
            } else {
                peer.volume = beyond != None && excess == room ? peer.capacity : received;
                id = receiver;
            }
        }
    }
}

template <class FloorT>
void writeSurface(const grid::IcoGrid& grid, std::span<const FloorT> floor, std::span<const int32_t> ordered,
                  BasinWorkspace& ws, std::span<double> marine, std::span<double> fresh, std::span<double> head) {
    const size_t totalNodes = ws.nodes.size();
    int32_t* __restrict active = ws.ufParent.data();
    ws.surface.assign(totalNodes, Surface{});
    for (int32_t i = 0; i < int32_t(totalNodes); ++i) {
        active[i] = ufFind(active, i);
        const auto& node = ws.nodes[size_t(i)];
        if (active[i] != i || node.volume == 0.0) continue;
        auto& water = ws.surface[size_t(i)];
        water.remaining = node.volume;
        water.saltRemaining = std::clamp(node.saltVolume, 0.0, node.volume);
        water.saltFraction = std::clamp(water.saltRemaining / node.volume, 0.0, 1.0);
        // Seawater-majority basins (>50% saline) publish as marine bodies; freshwater-majority
        // and brackish lakes retain their freshwater identity while carrying strictly proportional
        // saline volume (zero binary-threshold salt teleportation or disconnected-basin dilution).
        water.marineDominated = water.saltRemaining > 0.5 * node.volume;
        if (node.parent != None && node.volume == node.capacity) {
            // Keep the exact sill height so rounding cannot wet a dry outlet.
            water.level = node.sillHeight;
            water.settled = true;
        }
    }

    const FloorT* __restrict floorPtr = floor.data();
    const double* __restrict cellArea = grid.area.data();
    int32_t* __restrict catchPtr = ws.catchment.data();
    for (int32_t cell : ordered) {
        const int32_t owner = active[catchPtr[cell]];
        catchPtr[cell] = owner;
        auto& water = ws.surface[size_t(owner)];
        if (water.remaining == 0.0) continue;
        if (water.lowest == None) water.lowest = cell;
        if (water.settled) continue;
        const double next = double(floorPtr[cell]);
        const double layer = (next - water.level) * water.area;
        if (water.remaining <= layer) {
            water.level = water.remaining == layer ? next : water.level + water.remaining / water.area;
            water.settled = true;
        } else {
            water.remaining -= layer;
            water.level = next;
            water.area += cellArea[cell];
        }
    }
    for (size_t i = 0; i < totalNodes; ++i) {
        auto& water = ws.surface[i];
        if (water.lowest == None) continue;
        const auto& node = ws.nodes[i];
        if (!water.settled) water.level += water.remaining / water.area;
        if (node.parent != None) water.level = std::min(water.level, node.sillHeight);
        water.remaining = node.volume;
    }

    std::fill(marine.begin(), marine.end(), 0.0);
    std::fill(fresh.begin(), fresh.end(), 0.0);
    for (int32_t cell : ordered) {
        const int32_t owner = catchPtr[cell];
        auto& water = ws.surface[size_t(owner)];
        const double z = double(floorPtr[cell]);
        if (water.remaining <= 0.0 || z >= water.level) continue;
        const double placed = std::min(water.remaining, (water.level - z) * cellArea[cell]);
        if (water.marineDominated) {
            marine[size_t(cell)] = placed;
        } else if (water.saltRemaining > 0.0) {
            const double saltPlaced = std::min({placed, water.saltRemaining, placed * water.saltFraction});
            marine[size_t(cell)] = saltPlaced;
            fresh[size_t(cell)] = placed - saltPlaced;
            water.saltRemaining -= saltPlaced;
        } else {
            fresh[size_t(cell)] = placed;
        }
        head[size_t(cell)] = water.level;
        water.remaining -= placed;
    }
    for (auto& water : ws.surface) {
        if (water.lowest == None) continue;
        const size_t low = size_t(water.lowest);
        if (water.remaining > 0.0) {
            if (water.marineDominated) {
                marine[low] += water.remaining;
            } else if (water.saltRemaining > 0.0) {
                const double saltPlaced = std::min(water.remaining, water.saltRemaining);
                marine[low] += saltPlaced;
                fresh[low] += water.remaining - saltPlaced;
                water.saltRemaining -= saltPlaced;
            } else {
                fresh[low] += water.remaining;
            }
            if (water.level > double(floorPtr[low])) head[low] = water.level;
        }
        if (!water.marineDominated && water.saltRemaining > 0.0 && fresh[low] > 0.0) {
            const double adj = std::min(fresh[low], water.saltRemaining);
            marine[low] += adj;
            fresh[low] -= adj;
            water.saltRemaining -= adj;
        }
    }
}

template <class FloorT>
void settleSphereWaterBasinsImpl(const grid::IcoGrid& grid, std::span<const FloorT> floor,
                                 std::span<double> marine, std::span<double> fresh, std::span<double> head,
                                 core::Workers* workers) {
    const size_t cells = size_t(grid.cells);
    if (floor.size() != cells || marine.size() != cells || fresh.size() != cells || head.size() != cells)
        throw std::invalid_argument("standing-water fields must match the grid");
    bool wet = false;
    for (size_t i = 0; i < cells; ++i) {
        if (!std::isfinite(floor[i]) || !std::isfinite(marine[i]) || !std::isfinite(fresh[i]) ||
            marine[i] < 0.0 || fresh[i] < 0.0)
            throw std::invalid_argument("invalid standing-water cell");
        wet |= marine[i] > 0.0 || fresh[i] > 0.0;
    }
    std::fill(head.begin(), head.end(), ocean::DryWaterLevel);
    if (!wet) return;

    auto& ws = basinWorkspace();
    profile::StepProfile* prof = profile::activeProfile();
    bool isAllFloat = true;
    std::span<const int32_t> ordered;
    {
        profile::ScopedTimer t(prof ? &prof->basinSortUs : nullptr);
        ordered = sortCellsByFloor(floor, ws, isAllFloat);
    }
    int32_t leafCount = 0;
    {
        profile::ScopedTimer t(prof ? &prof->basinCatchUs : nullptr);
        leafCount = buildCatchmentsAndTree(grid, floor, ordered, isAllFloat, marine, fresh, ws, workers);
    }
    {
        profile::ScopedTimer t(prof ? &prof->basinSpillUs : nullptr);
        spillBasins(ws, leafCount);
    }
    {
        profile::ScopedTimer t(prof ? &prof->basinWriteUs : nullptr);
        writeSurface(grid, floor, ordered, ws, marine, fresh, head);
    }
}

} // namespace

void settleSphereWaterBasins(const grid::IcoGrid& grid, std::span<const double> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head,
                             core::Workers* workers) {
    settleSphereWaterBasinsImpl(grid, floor, marine, fresh, head, workers);
}

void settleSphereWaterBasins(const grid::IcoGrid& grid, std::span<const float> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head,
                             core::Workers* workers) {
    settleSphereWaterBasinsImpl(grid, floor, marine, fresh, head, workers);
}

} // namespace derivean::sim
