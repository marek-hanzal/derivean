#include "structure/type/Collapse.hpp"

#include "structure/fn/Fragments.hpp"

namespace derivean {
namespace {

constexpr Cell Down{0, -1, 0};
// Stack order puts downward reach first. Ordinary terrain soon reaches a real streaming limit.
constexpr std::array<Cell, 6> Scan{{{0, 1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}, Down}};

enum class Support { Free, Fixed, Unknown };
struct Witness {
    Support support{Support::Free};
    Cell root, missing;
};
using Witnesses = std::unordered_map<Cell, Witness, CellHash>;

bool structural(Material material) {
    const Matter matter = materialInfo(material).matter;
    return matter == Matter::Solid || matter == Matter::Granular;
}

bool knownAt(const VoxelWorld& world, Cell point) {
    return known(world, chunkOf(point));
}

struct Region {
    std::vector<Cell> cells;
    Witness witness;
};

Region rigidRegion(const VoxelWorld& world, Cell seed, Witnesses& memo) {
    Region region{{seed}, {Support::Free, seed, {}}};
    std::unordered_set<Cell, CellHash> seen{seed};
    std::vector<Cell> stack{seed};
    while (!stack.empty() && region.witness.support == Support::Free) {
        const Cell point = stack.back();
        stack.pop_back();
        if (const auto old = memo.find(point); old != memo.end()) {
            region.witness = old->second;
            break;
        }
        if (materialAt(world, point) == Material::Bedrock) {
            region.witness = {Support::Fixed, seed, {}};
            break;
        }
        for (Cell direction : Scan) {
            const Cell next = point + direction;
            if (!knownAt(world, next)) {
                region.witness = {Support::Unknown, seed, chunkOf(next)};
                break;
            }
            const Material material = materialAt(world, next);
            if (structural(material) && material != Material::Leaf && seen.insert(next).second) {
                stack.push_back(next);
                region.cells.push_back(next);
            }
        }
    }
    if (region.witness.support != Support::Free) {
        for (Cell point : region.cells) memo.try_emplace(point, region.witness);
    }
    return region;
}

Region leafRegion(const VoxelWorld& world, Cell seed, Witnesses& rigid, std::unordered_set<Cell, CellHash>& retained) {
    Region region{{seed}, {Support::Free, seed, {}}};
    std::unordered_set<Cell, CellHash> seen{seed};
    for (size_t i = 0; i < region.cells.size() && region.witness.support != Support::Fixed; ++i) {
        for (Cell direction : Scan) {
            const Cell next = region.cells[i] + direction;
            if (!knownAt(world, next)) {
                region.witness = {Support::Unknown, seed, chunkOf(next)};
                continue;
            }
            const Material material = materialAt(world, next);
            if (!structural(material) || !seen.insert(next).second) continue;
            if (material == Material::Leaf) {
                region.cells.push_back(next);
            } else {
                const Witness anchor = rigidRegion(world, next, rigid).witness;
                if (anchor.support != Support::Free) region.witness = {anchor.support, seed, anchor.missing};
                if (anchor.support == Support::Fixed) break;
            }
        }
    }
    if (region.witness.support != Support::Free) retained.insert(region.cells.begin(), region.cells.end());
    return region;
}

// Distinct vertical columns carry compression through weak cells. A possible foundation past
// the loaded edge can support no more than the weakest known contact on that path.
// See docs/credits/landscape.md#voxel-support-and-granular-relaxation.
Witness weakBearings(const VoxelWorld& world, std::span<const Cell> region, Witnesses& rigid) {
    double mass = 0.0, fixed = 0.0, possible = 0.0;
    std::optional<Cell> missing;
    for (Cell point : region) {
        const auto& material = materialInfo(materialAt(world, point));
        mass += double(material.density) * VoxelVolume;
        Cell under = point + Down;
        if (!knownAt(world, under) || materialAt(world, under) != Material::Leaf) continue;
        float capacity = std::min(material.support, materialInfo(Material::Leaf).support);
        do { under = under + Down; } while (knownAt(world, under) && materialAt(world, under) == Material::Leaf);
        if (!knownAt(world, under)) {
            possible += capacity;
            if (!missing) missing = chunkOf(under);
            continue;
        }
        const Material base = materialAt(world, under);
        if (!structural(base)) continue;
        capacity = std::min(capacity, materialInfo(base).support);
        const Witness anchor = rigidRegion(world, under, rigid).witness;
        if (anchor.support == Support::Fixed) fixed += capacity;
        if (anchor.support == Support::Unknown) {
            possible += capacity;
            if (!missing) missing = anchor.missing;
        }
    }
    if (fixed >= mass) return {Support::Fixed, region.front(), {}};
    if (missing && fixed + possible >= mass) return {Support::Unknown, region.front(), *missing};
    return {Support::Free, region.front(), {}};
}

void breakLeaves(VoxelWorld& world, std::span<const Cell> falling, std::vector<Cell>& changed,
                 std::vector<Cell>& seeds, std::unordered_set<Cell, CellHash>& retained, CollapseResult& result) {
    for (Cell point : falling) {
        for (Cell below = point + Down; knownAt(world, below) && materialAt(world, below) == Material::Leaf; below = below + Down) {
            removeVoxel(world, below);
            changed.push_back(below);
            result.loose.emplace_back(below, Material::Leaf);
            for (Cell direction : Neighbors) {
                const Cell neighbor = below + direction;
                retained.erase(neighbor);
                seeds.push_back(neighbor);
            }
        }
    }
}

CollapseResult resolve(VoxelWorld& world, std::vector<Cell>& changed, std::vector<Cell>& seeds, CollapseQueue* queue) {
    CollapseResult result;
    Witnesses rigid;
    std::unordered_set<Cell, CellHash> retained;
    for (size_t i = 0; i < seeds.size(); ++i) {
        const Cell seed = seeds[i];
        if (!knownAt(world, seed)) {
            if (queue) queue->waiting.insert_or_assign(seed, chunkOf(seed));
            continue;
        }
        const Material material = materialAt(world, seed);
        if (!structural(material) || retained.contains(seed)) continue;
        const bool leaves = material == Material::Leaf;
        Region region = leaves ? leafRegion(world, seed, rigid, retained) : rigidRegion(world, seed, rigid);
        if (!leaves && region.witness.support == Support::Free) region.witness = weakBearings(world, region.cells, rigid);
        if (region.witness.support == Support::Unknown) {
            if (queue) queue->waiting.insert_or_assign(region.witness.root, region.witness.missing);
            retained.insert(region.cells.begin(), region.cells.end());
        } else if (region.witness.support == Support::Fixed) {
            retained.insert(region.cells.begin(), region.cells.end());
        } else {
            if (leaves) {
                // A cut can first detach the leaf bearing without directly touching
                // its rigid load. Retry that load after the leaves are removed.
                for (Cell point : region.cells)
                    for (Cell direction : Neighbors) {
                        const Cell next = point + direction;
                        if (!knownAt(world, next)) continue;
                        const Material neighbor = materialAt(world, next);
                        if (neighbor != Material::Leaf && structural(neighbor)) {
                            retained.erase(next);
                            seeds.push_back(next);
                        }
                    }
            } else {
                breakLeaves(world, region.cells, changed, seeds, retained, result);
                for (Cell point : region.cells)
                    for (Cell direction : Neighbors) {
                        const Cell next = point + direction;
                        if (materialAt(world, next) == Material::Leaf) {
                            retained.erase(next);
                            seeds.push_back(next);
                        }
                    }
            }
            extractFragments(world, changed, region.cells, result);
        }
    }
    return result;
}

} // namespace

CollapseResult collapse(VoxelWorld& world, std::vector<Cell>& changed, CollapseQueue* queue, size_t first) {
    std::vector<Cell> seeds;
    for (size_t i = first; i < changed.size(); ++i)
        for (Cell direction : Neighbors) seeds.push_back(changed[i] + direction);
    return resolve(world, changed, seeds, queue);
}

CollapseResult retryCollapse(VoxelWorld& world, std::vector<Cell>& changed, CollapseQueue& queue) {
    std::vector<Cell> seeds;
    std::erase_if(queue.waiting, [&](const auto& waiting) {
        if (!known(world, waiting.second)) return false;
        seeds.push_back(waiting.first);
        return true;
    });
    std::sort(seeds.begin(), seeds.end());
    return resolve(world, changed, seeds, &queue);
}

} // namespace derivean
