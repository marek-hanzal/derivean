// Cohesive voxel structural island discovery, leaf load-path evaluation & collapse splitting (~348 lines).
#include "structure/type/Collapse.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>

namespace derivean {
namespace {

constexpr int GroundDepth = 4 * VoxelsPerMeter;       // vertical foundation depth below cut that anchors to ground
constexpr size_t MaxClosedAnchor = 256;               // solid voxels in closed test world that act as ground slab

bool isStructural(Material m) {
    return m != Material::Air && m != Unloaded && materialInfo(m).matter != Matter::Liquid;
}

struct Island {
    std::vector<Cell> cells;
    std::vector<std::pair<int, float>> links;   // other island, the capacity of the leaf between; a few at most
    float mass{};
    float direct{};
    bool stable{};
};

void link(Island& island, int other, float capacity) {
    const auto found = std::find_if(island.links.begin(), island.links.end(), [other](const auto& entry) { return entry.first == other; });
    if (found == island.links.end()) island.links.emplace_back(other, capacity);
    else found->second += capacity;
}

void discover(const VoxelWorld& world, int anchorY, std::unordered_map<Cell, int, CellHash>& owners,
              std::vector<Island>& islands, std::vector<Cell>& seeds) {
    for (size_t nextSeed = 0; nextSeed < seeds.size(); ++nextSeed) {
        const Cell seed = seeds[nextSeed];
        const Material seedMat = materialAt(world, seed);
        if (!isStructural(seedMat) || owners.contains(seed)) continue;
        const bool weak = seedMat == Material::Leaf;
        islands.emplace_back();
        Island& island = islands.back();
        const int id = int(islands.size());
        island.cells.push_back(seed);
        owners.emplace(seed, id);
        bool anchored = !weak && seed.y <= anchorY;
        for (size_t i = 0; i < island.cells.size() && !anchored; ++i) {
            const Cell point = island.cells[i];
            const Material mat = materialAt(world, point);
            const auto& material = materialInfo(mat);
            island.mass += material.density * VoxelVolume;
            if (!weak && point.y <= anchorY) {
                anchored = true;
                break;
            }
            for (Cell delta : Neighbors) {
                const Cell neighbor = point + delta;
                const Material other = materialAt(world, neighbor);
                if (!isStructural(other)) continue;
                if (neighbor.y <= anchorY) {
                    if (!weak) {
                        anchored = true;
                        break;
                    }
                    island.direct += std::min(material.support, materialInfo(other).support);
                    continue;
                }
                const auto it = owners.find(neighbor);
                if (it != owners.end()) {
                    // Inherit ground anchoring across same-class sub-islands so >MaxClosedAnchor
                    // closed-world slabs cannot fracture when reached from multiple seeds (DREV-037).
                    if (!weak && other != Material::Leaf && it->second != id
                        && islands[size_t(it->second) - 1].direct > 0.0f) {
                        anchored = true;
                        break;
                    }
                    continue;
                }
                if ((other == Material::Leaf) == weak) {
                    if (!weak && island.cells.size() >= MaxClosedAnchor) {
                        anchored = true;
                        break;
                    }
                    owners.emplace(neighbor, id);
                    island.cells.push_back(neighbor);
                } else {
                    seeds.push_back(neighbor);
                }
            }
        }
        if (anchored) island.direct = 1e30f;
    }

    // Weak material is an explicit load path between islands. A single leaf face cannot
    // donate the strength of the solid block behind it.
    for (size_t i = 0; i < islands.size(); ++i) {
        Island& island = islands[i];
        if (island.cells.empty() || materialAt(world, island.cells.front()) != Material::Leaf) continue;
        for (Cell point : island.cells) {
            for (Cell delta : Neighbors) {
                const auto it = owners.find(point + delta);
                if (it == owners.end()) continue;
                const int other = it->second - 1;
                if (other < 0 || other == int(i)) continue;
                const float capacity = materialInfo(Material::Leaf).support;
                link(island, other, capacity);
                link(islands[size_t(other)], int(i), capacity);
            }
        }
    }
}

// Compact 64 KB-per-chunk flat state grid for streamed collapse discovery (zero per-voxel hash mallocs; DREV-037).
// Values: 0 = unvisited, id = island index (1-based).
struct ChunkOwnerGrid {
    static constexpr int Volume = ChunkSide * ChunkSide * ChunkSide;
    std::unordered_map<Cell, std::unique_ptr<std::array<uint16_t, Volume>>, CellHash> chunks;
    Cell cachedKey{INT32_MAX, INT32_MAX, INT32_MAX};
    std::array<uint16_t, Volume>* cachedPtr{};

    std::array<uint16_t, Volume>* get(Cell ck, bool create) {
        if (ck == cachedKey && cachedPtr) return cachedPtr;
        auto it = chunks.find(ck);
        if (it == chunks.end()) {
            if (!create) return nullptr;
            auto arr = std::make_unique<std::array<uint16_t, Volume>>();
            arr->fill(0);
            it = chunks.emplace(ck, std::move(arr)).first;
        }
        cachedKey = ck;
        cachedPtr = it->second.get();
        return cachedPtr;
    }

    uint16_t read(Cell point) {
        const Cell ck = chunkOf(point);
        auto* arr = get(ck, false);
        if (!arr) return 0;
        const Cell loc = point - ck * ChunkSide;
        return (*arr)[size_t((loc.y * ChunkSide + loc.z) * ChunkSide + loc.x)];
    }

    void write(Cell point, uint16_t id) {
        const Cell ck = chunkOf(point);
        auto* arr = get(ck, true);
        const Cell loc = point - ck * ChunkSide;
        (*arr)[size_t((loc.y * ChunkSide + loc.z) * ChunkSide + loc.x)] = id;
    }
};

// Streamed worlds traverse loaded solid voxels without an artificial voxel-count anchor cutoff (DREV-037):
// only genuine unloaded chunks or downward foundation (`point.y <= anchorY`) anchor a piece, while any
// completely detached floating block inside loaded chunks collapses regardless of size.
// Lowest-Y-first bucketed expansion scans the bottom skin first so supported slabs hit their pillar in < 1 ms.
void discoverGrounded(const VoxelWorld& world, int anchorY, std::vector<Island>& islands, std::span<const Cell> seeds) {
    constexpr std::array<Cell, 6> Dive{{{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {0, -1, 0}}};
    ChunkOwnerGrid owners;
    std::vector<std::vector<Cell>> buckets;
    int baseY = 0;

    auto pushOpen = [&](Cell p, int& minY) {
        if (buckets.empty()) {
            baseY = p.y - 32;
            buckets.resize(64);
        } else if (p.y < baseY) {
            const int shift = (baseY - p.y) + 32;
            buckets.insert(buckets.begin(), size_t(shift), std::vector<Cell>{});
            baseY -= shift;
        } else if (p.y >= baseY + int(buckets.size())) {
            buckets.resize(size_t(p.y - baseY + 32));
        }
        buckets[size_t(p.y - baseY)].push_back(p);
        if (p.y < minY) minY = p.y;
    };

    for (Cell seed : seeds) {
        if (islands.size() >= 65535) break;
        const Material seedMat = materialAt(world, seed);
        if (!isStructural(seedMat) || owners.read(seed) != 0) continue;
        islands.emplace_back();
        Island& island = islands.back();
        const uint16_t id = uint16_t(islands.size());
        owners.write(seed, id);
        for (auto& b : buckets) b.clear();
        int minY = seed.y;
        int openCount = 0;
        pushOpen(seed, minY);
        ++openCount;

        while (openCount > 0 && !island.stable) {
            while (minY < baseY + int(buckets.size()) && buckets[size_t(minY - baseY)].empty()) ++minY;
            if (minY >= baseY + int(buckets.size())) break;
            auto& bucket = buckets[size_t(minY - baseY)];
            const Cell point = bucket.back();
            bucket.pop_back();
            --openCount;
            island.cells.push_back(point);
            if (point.y <= anchorY) {
                island.stable = true;
                break;
            }
            for (Cell delta : Dive) {
                const Cell neighbor = point + delta;
                const Material other = materialAt(world, neighbor);
                if (other == Unloaded) {
                    island.stable = true;
                    break;
                }
                if (!isStructural(other)) continue;
                if (neighbor.y <= anchorY) {
                    island.stable = true;
                    break;
                }
                const uint16_t existing = owners.read(neighbor);
                if (existing != 0) {
                    if (existing != id && islands[size_t(existing) - 1].stable) {
                        island.stable = true;
                        break;
                    }
                    continue;
                }
                owners.write(neighbor, id);
                pushOpen(neighbor, minY);
                ++openCount;
            }
        }
        if (island.stable) island.cells.clear();
    }
}

void carryLoads(std::vector<Island>& islands) {
    for (Island& island : islands) island.stable = island.direct >= island.mass;
    for (Island& island : islands) {
        if (island.stable) continue;
        float support = island.direct;
        for (const auto [id, capacity] : island.links) {
            const Island& other = islands[size_t(id)];
            support += std::min(capacity, std::max(0.0f, other.direct - other.mass));
        }
        island.stable = support >= island.mass;
    }
}

void crushLeaves(VoxelWorld& world, std::unordered_map<Cell, int, CellHash>& owners,
                 const std::vector<Island>& islands, std::vector<Cell>& changed) {
    for (const Island& island : islands) {
        if (island.stable || island.cells.empty() || materialAt(world, island.cells.front()) == Material::Leaf) continue;
        for (Cell point : island.cells) {
            Cell below = point + Cell{0, -1, 0};
            while (materialAt(world, below) == Material::Leaf) {
                removeVoxel(world, below);
                owners.erase(below);
                changed.push_back(below);
                --below.y;
            }
        }
    }
}

void extract(VoxelWorld& world, std::vector<Cell>& changed, const std::vector<Cell>& cells, CollapseResult& detached) {
    Voxels voxels(boundsOf(cells));
    float mass = 0;
    float weightedFriction = 0;
    for (Cell point : cells) {
        const Material material = materialAt(world, point);
        if (!isStructural(material)) continue;
        const auto& info = materialInfo(material);
        removeVoxel(world, point);
        changed.push_back(point);
        if (info.matter == Matter::Granular) {
            detached.loose.emplace_back(point, material);
            continue;
        }
        const float weight = info.density * VoxelVolume;
        mass += weight;
        weightedFriction += weight * info.friction;
        voxels[point] = material;
    }
    if (mass > 0) detached.pieces.push_back({std::move(voxels), mass, weightedFriction / mass});
}

} // namespace

CollapseResult collapse(VoxelWorld& world, std::vector<Cell>& changed) {
    if (changed.empty()) return {};
    const Bounds cut = boundsOf(changed);
    const int anchorY = cut.min.y - GroundDepth;
    std::unordered_map<Cell, int, CellHash> owners;
    owners.reserve(512);
    std::vector<Cell> seeds;
    seeds.reserve(changed.size() * 6);
    for (Cell hole : changed) {
        for (Cell direction : Neighbors) seeds.push_back(hole + direction);
    }
    std::vector<Island> islands;
    if (world.streamed) {
        discoverGrounded(world, anchorY, islands, seeds);
        // Crush leaf columns beneath falling rock just like closed worlds so leaves never fuse into rock debris (DREV-037).
        for (const Island& island : islands) {
            if (island.stable || island.cells.empty()) continue;
            for (Cell point : island.cells) {
                const Material m = materialAt(world, point);
                if (!isStructural(m) || m == Material::Leaf) continue;
                Cell below = point + Cell{0, -1, 0};
                while (materialAt(world, below) == Material::Leaf) {
                    removeVoxel(world, below);
                    changed.push_back(below);
                    --below.y;
                }
            }
        }
        CollapseResult detached;
        for (const Island& island : islands) {
            if (island.stable || island.cells.empty()) continue;
            extract(world, changed, island.cells, detached);
        }
        return detached;
    }
    discover(world, anchorY, owners, islands, seeds);
    carryLoads(islands);
    crushLeaves(world, owners, islands, changed);

    CollapseResult detached;
    for (const Island& island : islands) {
        if (island.stable) continue;
        for (Cell seed : island.cells) {
            auto seedIt = owners.find(seed);
            if (seedIt == owners.end() || seedIt->second == 0) continue;
            std::vector<Cell> cells{seed};
            seedIt->second = 0;
            for (size_t i = 0; i < cells.size(); ++i) {
                for (Cell delta : Neighbors) {
                    const Cell point = cells[i] + delta;
                    auto it = owners.find(point);
                    if (it == owners.end() || it->second <= 0) continue;
                    if (islands[size_t(it->second) - 1].stable) continue;
                    it->second = 0;
                    cells.push_back(point);
                }
            }
            extract(world, changed, cells, detached);
        }
    }
    return detached;
}

} // namespace derivean
