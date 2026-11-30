// Closed-basin descent, saddle routing and terrace geometry form one solve (329 lines).
// Barnes, Callaghan & Wickert (2020, 2021), docs/credits/landscape.md.
#include "sphere/fn/SphereWaterBasins.hpp"

#include "sphere/type/IcoGrid.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace derivean::sim {
namespace {

constexpr int32_t None = -1;

struct HeapNode {
    double height;
    int32_t index;              // cell for a terrace, edge for a saddle
    int32_t receiver = None;    // initial catchment on the other side of a saddle
    int32_t left = None, right = None;
    int32_t rank = 1;
};

// Leftist heaps allow an entire flooded component's remaining events to meld
// without rescanning its cells. Each directed saddle uses the same edge key.
int32_t meld(std::vector<HeapNode>& nodes, int32_t a, int32_t b) {
    if (a == None) return b;
    if (b == None) return a;
    // The right spine of a leftist heap has length <= floor(log2(N + 1)) < 64.
    int32_t spine[64];
    int depth = 0;
    while (a != None && b != None) {
        if (nodes[b].height < nodes[a].height || (nodes[b].height == nodes[a].height && nodes[b].index < nodes[a].index))
            std::swap(a, b);
        spine[depth++] = a;
        a = nodes[a].right;
    }
    int32_t merged = a != None ? a : b;
    while (depth > 0) {
        const int32_t nodeId = spine[--depth];
        auto& root = nodes[nodeId];
        root.right = merged;
        const int32_t leftRank = root.left == None ? 0 : nodes[root.left].rank;
        const int32_t rightRank = root.right == None ? 0 : nodes[root.right].rank;
        if (leftRank < rightRank) {
            std::swap(root.left, root.right);
            root.rank = leftRank + 1;
        } else {
            root.rank = rightRank + 1;
        }
        merged = nodeId;
    }
    return merged;
}

int32_t removeTop(std::vector<HeapNode>& nodes, int32_t top) {
    return meld(nodes, nodes[top].left, nodes[top].right);
}

struct Basin {
    int32_t parent;
    int32_t terraces = None, saddles = None;
    int32_t treeSize = 1;
    double volume{};        // freshwater during gathering, then total liquid
    double seawaterInput{}; // seawater gathered from the starting terrain
    double level{};         // upper limit of the integrated terraces
    double area{};          // area included up to level
    double capacity{};      // liquid capacity at level
    bool seawater{};         // the connected water received marine liquid
};

struct Surface {
    int32_t lowest = None;
    double level = DryWaterLevel;
    double area{};
    double remaining{};
    bool settled{};
};

struct TerrainBasins {
    const IcoGrid& grid;
    std::span<const double> floor;
    std::vector<int32_t> catchment;
    std::vector<Basin> basins;
    std::vector<HeapNode> terraces, saddles;
};

int32_t rootOf(std::vector<Basin>& basins, int32_t i) {
    while (basins[i].parent != i) {
        basins[i].parent = basins[basins[i].parent].parent;
        i = basins[i].parent;
    }
    return i;
}

bool lower(const TerrainBasins& terrain, int32_t a, int32_t b) {
    return std::tie(terrain.floor[a], a) < std::tie(terrain.floor[b], b);
}

void buildCatchments(TerrainBasins& terrain, std::span<const int32_t> ordered,
                     std::span<const double> marine, std::span<const double> fresh) {
    const auto& grid = terrain.grid;
    terrain.catchment.resize(ordered.size());
    terrain.terraces.resize(ordered.size());
    terrain.saddles.reserve(2 * grid.edges.size());
    for (int32_t cell : ordered) {
        int32_t downhill = cell;
        for (int k = 0; k < grid.degree[cell]; ++k) {
            const int32_t neighbor = grid.neighbors[cell][k];
            if (lower(terrain, neighbor, downhill)) downhill = neighbor;
        }
        if (downhill == cell) {
            terrain.catchment[cell] = int32_t(terrain.basins.size());
            terrain.basins.push_back({terrain.catchment[cell]});
        } else {
            terrain.catchment[cell] = terrain.catchment[downhill];
        }
        auto& basin = terrain.basins[terrain.catchment[cell]];
        basin.volume += fresh[cell];
        basin.seawaterInput += marine[cell];
        terrain.terraces[cell] = {terrain.floor[cell], cell};
        basin.terraces = meld(terrain.terraces, basin.terraces, cell);
    }
    for (auto& basin : terrain.basins) {
        const double total = basin.volume + basin.seawaterInput;
        // A contribution below the volume's precision cannot label the body.
        basin.seawater = total > basin.volume;
        basin.volume = total;
    }

    for (size_t i = 0; i < grid.edges.size(); ++i) {
        const auto& edge = grid.edges[i];
        const int32_t left = terrain.catchment[edge.left], right = terrain.catchment[edge.right];
        if (left == right) continue;
        const double height = std::max(terrain.floor[edge.left], terrain.floor[edge.right]);
        const auto addSaddle = [&](int32_t from, int32_t to) {
            const int32_t next = int32_t(terrain.saddles.size());
            terrain.saddles.push_back({height, int32_t(i), to});
            auto& outlet = terrain.basins[from].saddles;
            outlet = meld(terrain.saddles, outlet, next);
        };
        addSaddle(left, right);
        addSaddle(right, left);
    }
}

void raiseCapacity(TerrainBasins& terrain, Basin& basin, double level) {
    // Once reciprocal outlets merge, their next exterior sill is no lower.
    // Integrate height increments to avoid subtracting large datum moments.
    while (basin.terraces != None && terrain.terraces[basin.terraces].height <= level) {
        const auto& terrace = terrain.terraces[basin.terraces];
        if (basin.area > 0.0) basin.capacity += basin.area * (terrace.height - basin.level);
        basin.level = terrace.height;
        basin.area += terrain.grid.area[terrace.index];
        basin.terraces = removeTop(terrain.terraces, basin.terraces);
    }
    basin.capacity += basin.area * (level - basin.level);
    basin.level = level;
}

int32_t outletOf(TerrainBasins& terrain, int32_t id) {
    auto& basin = terrain.basins[id];
    while (basin.saddles != None) {
        const auto& saddle = terrain.saddles[basin.saddles];
        const int32_t receiver = rootOf(terrain.basins, saddle.receiver);
        if (receiver != id) {
            raiseCapacity(terrain, basin, saddle.height);
            return receiver;
        }
        basin.saddles = removeTop(terrain.saddles, basin.saddles);
    }
    return None; // the closed sphere has no external sink
}

int32_t joinBasins(TerrainBasins& terrain, int32_t a, int32_t b, double surplus) {
    if (terrain.basins[a].treeSize < terrain.basins[b].treeSize) std::swap(a, b);
    auto& root = terrain.basins[a];
    auto& child = terrain.basins[b];
    child.parent = a;
    root.treeSize += child.treeSize;
    root.area += child.area;
    root.seawater |= child.seawater;
    root.capacity += child.capacity;
    root.volume = root.capacity + surplus;
    root.terraces = meld(terrain.terraces, root.terraces, child.terraces);
    root.saddles = meld(terrain.saddles, root.saddles, child.saddles);
    return a;
}

void spillBasins(TerrainBasins& terrain) {
    std::vector<size_t> visited(terrain.basins.size(), 0);
    size_t route = 0;
    for (int32_t seed = 0; seed < int32_t(terrain.basins.size()); ++seed) {
        int32_t id = rootOf(terrain.basins, seed);
        ++route;
        for (;;) {
            if (visited[id] == route) throw std::logic_error("marine spill revisited a basin without joining");
            visited[id] = route;
            auto& basin = terrain.basins[id];
            if (basin.volume == 0.0) break;
            const int32_t receiver = outletOf(terrain, id);
            // A column written at its sill can round back a few ulps
            // higher when its terraces are gathered. Keep that residue
            // in the source since it cannot establish a mixing path.
            if (receiver == None || basin.volume - basin.capacity <= 1.0e-12 * basin.volume) break;
            const double excess = basin.volume - basin.capacity;
            auto& peer = terrain.basins[receiver];
            const double received = peer.volume + excess;
            // Keep a sub-representable spill in its source. It can neither
            // join the two basins nor mark the receiver as seawater.
            if (received == peer.volume) break;
            basin.volume = basin.capacity;
            peer.seawater |= basin.seawater;
            if (basin.volume == 0.0) basin.seawater = false;
            const int32_t beyond = outletOf(terrain, receiver);
            const double room = std::max(0.0, peer.capacity - peer.volume);
            // Surface reaches a shared sill on both sides before it can move higher.
            // Fixed edge keys resolve equal outlets consistently in both directions.
            if (beyond == id && received - peer.capacity > 1.0e-12 * received) {
                const double surplus = (excess - room) + std::max(0.0, peer.volume - peer.capacity);
                id = joinBasins(terrain, id, receiver, surplus);
                ++route;
            } else {
                peer.volume = beyond != None && excess == room ? peer.capacity : received;
                id = receiver;
            }
        }
    }
}

void writeSurface(TerrainBasins& terrain, std::span<const int32_t> ordered,
                  std::span<double> marine, std::span<double> fresh, std::span<double> head) {
    std::vector<Surface> surface(terrain.basins.size());
    for (int32_t i = 0; i < int32_t(terrain.basins.size()); ++i) {
        const auto& basin = terrain.basins[i];
        if (basin.parent != i || basin.volume == 0.0) continue;
        auto& water = surface[i];
        water.remaining = basin.volume;
        if (outletOf(terrain, i) != None && basin.volume == basin.capacity) {
            // Keep the exact sill height so rounding cannot wet a dry outlet.
            water.level = basin.level;
            water.settled = true;
        }
    }

    for (int32_t cell : ordered) {
        auto& owner = terrain.catchment[cell];
        owner = rootOf(terrain.basins, owner);
        auto& water = surface[owner];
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
    for (size_t i = 0; i < surface.size(); ++i) {
        auto& water = surface[i];
        if (water.lowest == None) continue;
        const auto& basin = terrain.basins[i];
        if (!water.settled) water.level += water.remaining / water.area;
        if (basin.saddles != None) water.level = std::min(water.level, basin.level);
        water.remaining = basin.volume;
    }

    std::fill(marine.begin(), marine.end(), 0.0);
    std::fill(fresh.begin(), fresh.end(), 0.0);
    for (int32_t cell : ordered) {
        const int32_t owner = terrain.catchment[cell];
        auto& water = surface[owner];
        if (water.remaining <= 0.0 || terrain.floor[cell] >= water.level) continue;
        const double placed = std::min(water.remaining, (water.level - terrain.floor[cell]) * terrain.grid.area[cell]);
        auto stock = terrain.basins[owner].seawater ? marine : fresh;
        stock[cell] = placed;
        head[cell] = water.level;
        water.remaining -= placed;
    }
    for (const auto& water : surface) {
        if (water.lowest == None || water.remaining <= 0.0) continue;
        // Preserve the stock left by rounding the common head, including an
        // unresolved liquid film thinner than the datum's representable depth.
        const int32_t owner = terrain.catchment[water.lowest];
        auto stock = terrain.basins[owner].seawater ? marine : fresh;
        stock[water.lowest] += water.remaining;
        if (water.level > terrain.floor[water.lowest]) head[water.lowest] = water.level;
    }
}

} // namespace

void settleSphereWaterBasins(const IcoGrid& grid, std::span<const double> floor,
                             std::span<double> marine, std::span<double> fresh, std::span<double> head) {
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

    TerrainBasins terrain{grid, floor, {}, {}, {}, {}};
    // Pack {floor[i], i} contiguously so std::sort avoids random floor[] indirections.
    std::vector<std::pair<double, int32_t>> keyed(cells);
    for (size_t i = 0; i < cells; ++i) keyed[i] = {floor[i], int32_t(i)};
    std::sort(keyed.begin(), keyed.end());
    std::vector<int32_t> ordered(cells);
    for (size_t i = 0; i < cells; ++i) ordered[i] = keyed[i].second;
    buildCatchments(terrain, ordered, marine, fresh);
    spillBasins(terrain);
    writeSurface(terrain, ordered, marine, fresh, head);
}

} // namespace derivean::sim
