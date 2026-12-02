// Closed-basin descent, saddle routing and terrace geometry form one solve (655 lines).
// Barnes, Callaghan & Wickert (2020, 2021), docs/credits/landscape.md.
// Uses byte-skipping LSD radix sort on order-preserving IEEE-754 keys and intrusive
// pairing heaps (Fredman et al. 1986) for O(1) meld and sorted terrace insertion.
#include "sphere/fn/SphereWaterBasins.hpp"

#include "core/service/Workers.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/type/IcoGrid.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace derivean::sim {
namespace {

constexpr int32_t None = -1;

// 8-byte intrusive pairing-heap node for terraces (key is (floor[cell], cell)).
struct TerraceLink {
    int32_t child = None;
    int32_t sibling = None;
};

// 24-byte intrusive pairing-heap node for saddles (key is (height, edge)).
struct SaddleNode {
    double height{};
    int32_t edge{};
    int32_t receiver = None;
    int32_t child = None;
    int32_t sibling = None;
};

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

inline int32_t meldTerraces(std::span<const double> floor, std::vector<TerraceLink>& links, int32_t a, int32_t b) {
    if (a == None) return b;
    if (b == None) return a;
    if (floor[b] < floor[a] || (floor[b] == floor[a] && b < a)) std::swap(a, b);
    links[b].sibling = links[a].child;
    links[a].child = b;
    return a;
}

int32_t removeTopTerrace(std::span<const double> floor, std::vector<TerraceLink>& links,
                         std::vector<int32_t>& passBuf, int32_t top) {
    int32_t c = links[top].child;
    if (c == None) return None;
    if (links[c].sibling == None) return c;
    passBuf.clear();
    while (c != None) {
        int32_t a = c;
        int32_t b = links[a].sibling;
        links[a].sibling = None;
        if (b != None) {
            c = links[b].sibling;
            links[b].sibling = None;
            passBuf.push_back(meldTerraces(floor, links, a, b));
        } else {
            c = None;
            passBuf.push_back(a);
        }
    }
    int32_t merged = passBuf.back();
    for (size_t i = passBuf.size() - 1; i > 0; --i)
        merged = meldTerraces(floor, links, passBuf[i - 1], merged);
    return merged;
}

inline int32_t meldSaddles(std::vector<SaddleNode>& nodes, int32_t a, int32_t b) {
    if (a == None) return b;
    if (b == None) return a;
    if (nodes[b].height < nodes[a].height || (nodes[b].height == nodes[a].height && nodes[b].edge < nodes[a].edge))
        std::swap(a, b);
    nodes[b].sibling = nodes[a].child;
    nodes[a].child = b;
    return a;
}

int32_t removeTopSaddle(std::vector<SaddleNode>& nodes, std::vector<int32_t>& passBuf, int32_t top) {
    int32_t c = nodes[top].child;
    if (c == None) return None;
    if (nodes[c].sibling == None) return c;
    passBuf.clear();
    while (c != None) {
        int32_t a = c;
        int32_t b = nodes[a].sibling;
        nodes[a].sibling = None;
        if (b != None) {
            c = nodes[b].sibling;
            nodes[b].sibling = None;
            passBuf.push_back(meldSaddles(nodes, a, b));
        } else {
            c = None;
            passBuf.push_back(a);
        }
    }
    int32_t merged = passBuf.back();
    for (size_t i = passBuf.size() - 1; i > 0; --i)
        merged = meldSaddles(nodes, passBuf[i - 1], merged);
    return merged;
}

struct Basin {
    int32_t parent;
    int32_t terraces = None, terraceTail = None, saddles = None;
    int32_t treeSize = 1;
    double volume{};        // freshwater during gathering, then total liquid
    double seawaterInput{}; // seawater gathered from the starting terrain
    double saltVolume{};    // conserved saline water volume carried across basin spills/merges
    double level{};         // upper limit of the integrated terraces
    double area{};          // area included up to level
    double capacity{};      // liquid capacity at level
    bool seawater{};        // true once saline volume fraction exceeds freshwater brackish threshold
};

struct Surface {
    int32_t lowest = None;
    double level = DryWaterLevel;
    double area{};
    double remaining{};
    bool settled{};
};

struct CrossEdge {
    int32_t lo{};
    int32_t hi{};
    int32_t edge{};
    double height{};
};

struct SaddleMapSlot {
    uint64_t pairKey{};
    double height{};
    int32_t edge{};
    uint32_t stamp{};
};

struct BasinWorkspace {
    std::vector<uint32_t> fKeysA, fKeysB;
    std::vector<uint64_t> keysA, keysB;
    std::vector<int32_t> idxA, idxB;
    std::vector<int32_t> downhill;
    std::vector<int32_t> catchment;
    std::vector<Basin> basins;
    std::vector<TerraceLink> terraces;
    std::vector<SaddleNode> saddles;
    std::vector<std::vector<CrossEdge>> crossBlocks;
    std::vector<SaddleMapSlot> saddleMap;
    std::vector<uint32_t> dedupSlots;
    uint32_t mapStamp{0};
    std::vector<int32_t> passBuf;
    std::vector<size_t> visited;
    std::vector<Surface> surface;
};

BasinWorkspace& basinWorkspace() {
    static thread_local BasinWorkspace ws;
    return ws;
}

std::span<const int32_t> sortCellsByFloor(std::span<const double> floor, BasinWorkspace& ws) {
    const size_t cells = floor.size();
    ws.idxA.resize(cells);
    ws.idxB.resize(cells);
    if (cells == 0) return {ws.idxA.data(), 0};

    // Fast-path: planet elevations are 32-bit floats widened to double. When every floor[i]
    // is exactly representable as float, 3-pass (11+11+10 bit) LSD radix sort on uint32_t keys
    // produces the bit-identical ordering at ~4x lower bandwidth than 8-pass uint64_t radix.
    ws.fKeysA.resize(cells);
    uint32_t c0[2048]{}, c1[2048]{}, c2[1024]{};
    constexpr double MaxFloat = double(std::numeric_limits<float>::max());
    bool allFloat = true;
    for (size_t i = 0; i < cells; ++i) {
        const double v = floor[i];
        if (!(v >= -MaxFloat && v <= MaxFloat)) {
            allFloat = false;
            break;
        }
        const float f = float(v);
        if (double(f) != v) {
            allFloat = false;
            break;
        }
        const uint32_t k = floatToOrderKey(f);
        ws.fKeysA[i] = k;
        ws.idxA[i] = int32_t(i);
        ++c0[k & 0x7FFu];
        ++c1[(k >> 11) & 0x7FFu];
        ++c2[(k >> 22) & 0x3FFu];
    }
    if (allFloat) {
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
        const uint64_t k = doubleToOrderKey(floor[i]);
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

struct TerrainBasins {
    const IcoGrid& grid;
    std::span<const double> floor;
    BasinWorkspace& ws;
};

inline int32_t rootOf(std::vector<Basin>& basins, int32_t i) {
    while (basins[i].parent != i) {
        basins[i].parent = basins[basins[i].parent].parent;
        i = basins[i].parent;
    }
    return i;
}

void buildCatchments(TerrainBasins& terrain, std::span<const int32_t> ordered,
                     std::span<const double> marine, std::span<const double> fresh,
                     Workers* workers) {
    const auto& grid = terrain.grid;
    auto& ws = terrain.ws;
    const int n = int(ordered.size());
    ws.downhill.resize(size_t(n));
    ws.catchment.resize(size_t(n));
    ws.basins.clear();
    ws.terraces.assign(size_t(n), TerraceLink{});
    ws.saddles.clear();

    // Compute steepest-descent neighbor in cache-linear cell order in parallel so the
    // ascending-order catchment scan avoids random neighbor gathers.
    const auto findDownhill = [&](int begin, int end) {
        const double* __restrict floorPtr = terrain.floor.data();
        for (int cell = begin; cell < end; ++cell) {
            int32_t best = cell;
            double bestFloor = floorPtr[cell];
            const uint8_t deg = grid.degree[size_t(cell)];
            const auto& nbrs = grid.neighbors[size_t(cell)];
            for (int k = 0; k < deg; ++k) {
                const int32_t nb = nbrs[k];
                const double nbFloor = floorPtr[nb];
                if (nbFloor < bestFloor || (nbFloor == bestFloor && nb < best)) {
                    best = nb;
                    bestFloor = nbFloor;
                }
            }
            ws.downhill[size_t(cell)] = best;
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, findDownhill, 1024);
    else findDownhill(0, n);

    for (int32_t cell : ordered) {
        const int32_t downhill = ws.downhill[size_t(cell)];
        if (downhill == cell) {
            ws.catchment[cell] = int32_t(ws.basins.size());
            ws.basins.push_back({ws.catchment[cell]});
        } else {
            ws.catchment[cell] = ws.catchment[downhill];
        }
        auto& basin = ws.basins[ws.catchment[cell]];
        basin.volume += fresh[cell];
        basin.seawaterInput += marine[cell];
        // `ordered` visits cells in strictly ascending (floor[cell], cell) order.
        // Chaining via `.child` forms a valid degree-1 min-heap so every unmelded
        // pop is O(1) with zero comparisons (avoids degree-N star explosion).
        if (basin.terraces == None) {
            basin.terraces = basin.terraceTail = cell;
        } else {
            ws.terraces[basin.terraceTail].child = cell;
            basin.terraceTail = cell;
        }
    }
    for (auto& basin : ws.basins) {
        const double total = basin.volume + basin.seawaterInput;
        // Track conserved saline water volume instead of binary seawater flag propagation.
        basin.saltVolume = basin.seawaterInput;
        basin.volume = total;
        basin.seawater = total > 0.0 && basin.saltVolume > 1.0e-3 * total;
    }

    // Filter cross-catchment edges in parallel, then deduplicate parallel boundary edges
    // between the same catchment pair keeping only the unique minimum (height, edge) saddle.
    // Higher parallel edges between two basins can never be popped before their lowest saddle.
    const size_t edgeCount = grid.edges.size();
    constexpr size_t EdgeBlock = 4096;
    const int edgeBlocks = int((edgeCount + EdgeBlock - 1) / EdgeBlock);
    if (ws.crossBlocks.size() != size_t(edgeBlocks)) ws.crossBlocks.resize(size_t(edgeBlocks));
    for (auto& blk : ws.crossBlocks) blk.clear();
    const auto filterEdges = [&](int bBegin, int bEnd) {
        const int32_t* __restrict catchPtr = ws.catchment.data();
        const double* __restrict floorPtr = terrain.floor.data();
        for (int b = bBegin; b < bEnd; ++b) {
            auto& out = ws.crossBlocks[size_t(b)];
            const size_t first = size_t(b) * EdgeBlock;
            const size_t last = std::min(first + EdgeBlock, edgeCount);
            for (size_t i = first; i < last; ++i) {
                const auto& edge = grid.edges[i];
                int32_t left = catchPtr[edge.left], right = catchPtr[edge.right];
                if (left == right) continue;
                if (left > right) std::swap(left, right);
                const double height = std::max(floorPtr[edge.left], floorPtr[edge.right]);
                out.push_back({left, right, int32_t(i), height});
            }
        }
    };
    if (workers && edgeCount >= 12288 && edgeBlocks > 1) workers->parallelFor(edgeBlocks, filterEdges);
    else filterEdges(0, edgeBlocks);

    size_t crossCount = 0;
    for (const auto& blk : ws.crossBlocks) crossCount += blk.size();
    if (crossCount == 0) return;

    const size_t desiredCap = std::bit_ceil(std::max<size_t>(64, crossCount * 2));
    if (ws.saddleMap.size() < desiredCap) {
        ws.saddleMap.assign(desiredCap, SaddleMapSlot{});
        ws.mapStamp = 0;
    }
    ++ws.mapStamp;
    if (ws.mapStamp == 0) {
        for (auto& slot : ws.saddleMap) slot.stamp = 0;
        ws.mapStamp = 1;
    }
    const uint32_t stamp = ws.mapStamp;
    const size_t mask = ws.saddleMap.size() - 1;
    ws.dedupSlots.clear();
    ws.dedupSlots.reserve(crossCount);

    for (const auto& blk : ws.crossBlocks) {
        for (const auto& ce : blk) {
            const uint64_t key = (uint64_t(uint32_t(ce.lo)) << 32) | uint64_t(uint32_t(ce.hi));
            // SplitMix64 finalizer gives uniform open-addressing probes across arbitrary basin ids.
            uint64_t h = key;
            h ^= h >> 30;
            h *= 0xbf58476d1ce4e5b9ULL;
            h ^= h >> 27;
            size_t slot = size_t(h) & mask;
            while (ws.saddleMap[slot].stamp == stamp && ws.saddleMap[slot].pairKey != key)
                slot = (slot + 1) & mask;
            auto& entry = ws.saddleMap[slot];
            if (entry.stamp != stamp) {
                entry = {key, ce.height, ce.edge, stamp};
                ws.dedupSlots.push_back(uint32_t(slot));
            } else if (ce.height < entry.height || (ce.height == entry.height && ce.edge < entry.edge)) {
                entry.height = ce.height;
                entry.edge = ce.edge;
            }
        }
    }

    ws.saddles.reserve(ws.dedupSlots.size() * 2);
    for (uint32_t slot : ws.dedupSlots) {
        const auto& entry = ws.saddleMap[slot];
        const int32_t lo = int32_t(entry.pairKey >> 32);
        const int32_t hi = int32_t(entry.pairKey & 0xFFFFFFFFu);
        const auto addSaddle = [&](int32_t from, int32_t to) {
            const int32_t next = int32_t(ws.saddles.size());
            ws.saddles.push_back({entry.height, entry.edge, to, None, None});
            auto& outlet = ws.basins[from].saddles;
            outlet = meldSaddles(ws.saddles, outlet, next);
        };
        addSaddle(lo, hi);
        addSaddle(hi, lo);
    }
}

void raiseCapacity(TerrainBasins& terrain, Basin& basin, double level) {
    auto& ws = terrain.ws;
    while (basin.terraces != None && terrain.floor[basin.terraces] <= level) {
        const int32_t top = basin.terraces;
        const double height = terrain.floor[top];
        if (basin.area > 0.0) basin.capacity += basin.area * (height - basin.level);
        basin.level = height;
        basin.area += terrain.grid.area[top];
        basin.terraces = removeTopTerrace(terrain.floor, ws.terraces, ws.passBuf, top);
    }
    basin.capacity += basin.area * (level - basin.level);
    basin.level = level;
}

int32_t outletOf(TerrainBasins& terrain, int32_t id) {
    auto& ws = terrain.ws;
    auto& basin = ws.basins[id];
    while (basin.saddles != None) {
        const auto& saddle = ws.saddles[basin.saddles];
        const int32_t receiver = rootOf(ws.basins, saddle.receiver);
        if (receiver != id) {
            raiseCapacity(terrain, basin, saddle.height);
            return receiver;
        }
        basin.saddles = removeTopSaddle(ws.saddles, ws.passBuf, basin.saddles);
    }
    return None; // the closed sphere has no external sink
}

int32_t joinBasins(TerrainBasins& terrain, int32_t a, int32_t b, double surplus) {
    auto& ws = terrain.ws;
    if (ws.basins[a].treeSize < ws.basins[b].treeSize) std::swap(a, b);
    auto& root = ws.basins[a];
    auto& child = ws.basins[b];
    child.parent = a;
    root.treeSize += child.treeSize;
    root.area += child.area;
    root.saltVolume += child.saltVolume;
    root.capacity += child.capacity;
    root.volume = root.capacity + surplus;
    root.seawater = root.volume > 0.0 && root.saltVolume > 1.0e-3 * root.volume;
    root.terraces = meldTerraces(terrain.floor, ws.terraces, root.terraces, child.terraces);
    root.saddles = meldSaddles(ws.saddles, root.saddles, child.saddles);
    return a;
}

void spillBasins(TerrainBasins& terrain) {
    auto& ws = terrain.ws;
    ws.visited.assign(ws.basins.size(), 0);
    size_t route = 0;
    for (int32_t seed = 0; seed < int32_t(ws.basins.size()); ++seed) {
        int32_t id = rootOf(ws.basins, seed);
        ++route;
        for (;;) {
            if (ws.visited[id] == route) throw std::logic_error("marine spill revisited a basin without joining");
            ws.visited[id] = route;
            auto& basin = ws.basins[id];
            if (basin.volume == 0.0) break;
            const int32_t receiver = outletOf(terrain, id);
            if (receiver == None || basin.volume - basin.capacity <= 1.0e-12 * basin.volume) break;
            const double excess = basin.volume - basin.capacity;
            auto& peer = ws.basins[receiver];
            const double received = peer.volume + excess;
            if (received == peer.volume) break;
            const double saltOut = basin.volume > 0.0
                ? std::min(basin.saltVolume, excess * (basin.saltVolume / basin.volume))
                : 0.0;
            basin.saltVolume -= saltOut;
            peer.saltVolume += saltOut;
            basin.volume = basin.capacity;
            basin.seawater = basin.volume > 0.0 && basin.saltVolume > 1.0e-3 * basin.volume;
            const int32_t beyond = outletOf(terrain, receiver);
            const double room = std::max(0.0, peer.capacity - peer.volume);
            if (beyond == id && received - peer.capacity > 1.0e-12 * received) {
                const double surplus = (excess - room) + std::max(0.0, peer.volume - peer.capacity);
                id = joinBasins(terrain, id, receiver, surplus);
                ++route;
            } else {
                peer.volume = beyond != None && excess == room ? peer.capacity : received;
                peer.seawater = peer.volume > 0.0 && peer.saltVolume > 1.0e-3 * peer.volume;
                id = receiver;
            }
        }
    }
}

void writeSurface(TerrainBasins& terrain, std::span<const int32_t> ordered,
                  std::span<double> marine, std::span<double> fresh, std::span<double> head) {
    auto& ws = terrain.ws;
    const size_t basinCount = ws.basins.size();
    ws.surface.assign(basinCount, Surface{});
    bool anySeawater = false;
    int32_t maxSaltBasin = None;
    double maxSaltVol = 0.0;
    for (int32_t i = 0; i < int32_t(basinCount); ++i) {
        ws.basins[i].parent = rootOf(ws.basins, i);
        const auto& basin = ws.basins[i];
        if (basin.parent != i || basin.volume == 0.0) continue;
        if (basin.seawater) anySeawater = true;
        if (basin.saltVolume > maxSaltVol) {
            maxSaltVol = basin.saltVolume;
            maxSaltBasin = i;
        }
    }
    // Preserve the global marine reservoir if extreme dilution lowered every basin below
    // the brackish threshold while saline water is still present.
    if (!anySeawater && maxSaltBasin != None) ws.basins[maxSaltBasin].seawater = true;
    for (int32_t i = 0; i < int32_t(basinCount); ++i) {
        const auto& basin = ws.basins[i];
        if (basin.parent != i || basin.volume == 0.0) continue;
        auto& water = ws.surface[i];
        water.remaining = basin.volume;
        if (outletOf(terrain, i) != None && basin.volume == basin.capacity) {
            // Keep the exact sill height so rounding cannot wet a dry outlet.
            water.level = basin.level;
            water.settled = true;
        }
    }

    for (int32_t cell : ordered) {
        const int32_t owner = ws.basins[ws.catchment[cell]].parent;
        ws.catchment[cell] = owner;
        auto& water = ws.surface[owner];
        if (water.remaining == 0.0) continue;
        if (water.lowest == None) water.lowest = cell;
        if (water.settled) continue;
        const double next = terrain.floor[cell];
        const double layer = (next - water.level) * water.area;
        if (water.remaining <= layer) {
            water.level = water.remaining == layer ? next : water.level + water.remaining / water.area;
            water.settled = true;
        } else {
            water.remaining -= layer;
            water.level = next;
            water.area += terrain.grid.area[cell];
        }
    }
    for (size_t i = 0; i < basinCount; ++i) {
        auto& water = ws.surface[i];
        if (water.lowest == None) continue;
        const auto& basin = ws.basins[i];
        if (!water.settled) water.level += water.remaining / water.area;
        if (basin.saddles != None) water.level = std::min(water.level, basin.level);
        water.remaining = basin.volume;
    }

    std::fill(marine.begin(), marine.end(), 0.0);
    std::fill(fresh.begin(), fresh.end(), 0.0);
    for (int32_t cell : ordered) {
        const int32_t owner = ws.catchment[cell];
        auto& water = ws.surface[owner];
        if (water.remaining <= 0.0 || terrain.floor[cell] >= water.level) continue;
        const double placed = std::min(water.remaining, (water.level - terrain.floor[cell]) * terrain.grid.area[cell]);
        auto stock = ws.basins[owner].seawater ? marine : fresh;
        stock[cell] = placed;
        head[cell] = water.level;
        water.remaining -= placed;
    }
    for (const auto& water : ws.surface) {
        if (water.lowest == None || water.remaining <= 0.0) continue;
        const int32_t owner = ws.catchment[water.lowest];
        auto stock = ws.basins[owner].seawater ? marine : fresh;
        stock[water.lowest] += water.remaining;
        if (water.level > terrain.floor[water.lowest]) head[water.lowest] = water.level;
    }
}

} // namespace

void settleSphereWaterBasins(const IcoGrid& grid, std::span<const double> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head,
                             Workers* workers) {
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
    std::fill(head.begin(), head.end(), DryWaterLevel);
    if (!wet) return;

    auto& ws = basinWorkspace();
    SphereProfile* prof = activeSphereProfile();
    std::span<const int32_t> ordered;
    {
        ScopedSphereTimer t(prof ? &prof->basinSortUs : nullptr);
        ordered = sortCellsByFloor(floor, ws);
    }
    TerrainBasins terrain{grid, floor, ws};
    {
        ScopedSphereTimer t(prof ? &prof->basinCatchUs : nullptr);
        buildCatchments(terrain, ordered, marine, fresh, workers);
    }
    {
        ScopedSphereTimer t(prof ? &prof->basinSpillUs : nullptr);
        spillBasins(terrain);
    }
    {
        ScopedSphereTimer t(prof ? &prof->basinWriteUs : nullptr);
        writeSurface(terrain, ordered, marine, fresh, head);
    }
}

} // namespace derivean::sim
