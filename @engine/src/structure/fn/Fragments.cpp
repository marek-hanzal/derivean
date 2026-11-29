#include "structure/fn/Fragments.hpp"

#include <map>

namespace derivean {
namespace {

void extract(VoxelWorld& world, std::vector<Cell>& changed, std::span<const Cell> cells, CollapseResult& result) {
    Voxels volume(boundsOf(cells));
    double mass = 0.0, frictionMoment = 0.0;
    for (Cell point : cells) {
        const Material material = materialAt(world, point);
        if (!removeVoxel(world, point)) continue;
        changed.push_back(point);
        const auto& info = materialInfo(material);
        const double kg = double(info.density) * VoxelVolume;
        mass += kg;
        frictionMoment += kg * info.friction;
        volume[point] = material;
    }
    if (mass > 0.0) result.pieces.push_back({std::move(volume), float(mass), float(frictionMoment / mass)});
}

void extractConnected(VoxelWorld& world, std::vector<Cell>& changed, std::span<const Cell> cells, CollapseResult& result) {
    std::unordered_set<Cell, CellHash> pending(cells.begin(), cells.end());
    for (Cell seed : cells) {
        if (!pending.erase(seed)) continue;
        std::vector<Cell> component{seed};
        for (size_t i = 0; i < component.size(); ++i)
            for (Cell direction : Neighbors)
                if (const Cell next = component[i] + direction; pending.erase(next)) component.push_back(next);
        extract(world, changed, component, result);
    }
}

bool compact(Bounds bounds) {
    constexpr int DenseCellLimit = 1 << 20;
    const Cell span = bounds.size();
    return span.x <= DenseCellLimit / span.y / span.z;
}

} // namespace

void extractFragments(VoxelWorld& world, std::vector<Cell>& changed, std::vector<Cell>& cells, CollapseResult& result) {
    const size_t before = cells.size();
    std::erase_if(cells, [&](Cell point) {
        const Material material = materialAt(world, point);
        if (materialInfo(material).matter != Matter::Granular && material != Material::Leaf) return false;
        if (removeVoxel(world, point)) {
            changed.push_back(point);
            result.loose.emplace_back(point, material);
        }
        return true;
    });
    if (cells.empty()) return;
    if (compact(boundsOf(cells))) {
        if (cells.size() == before) extract(world, changed, cells, result);
        else extractConnected(world, changed, cells, result);
        return;
    }

    // A long thin fragment can have a huge mostly-empty bounding box. Partition only its extraction
    // into connected per-chunk pieces after its lack of support has already been established.
    std::map<Cell, std::vector<Cell>> bins;
    for (Cell point : cells) bins[chunkOf(point)].push_back(point);
    for (const auto& [key, points] : bins) extractConnected(world, changed, points, result);
}

} // namespace derivean
