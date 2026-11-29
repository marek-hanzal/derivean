#include "terrain/type/CoverMesh.hpp"

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr std::array<Cell, 4> Sides{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}};

inline uint8_t lipBase(const TerrainCover& cover, const ChunkCover& chunk, const Voxels& voxels,
                       Bounds area, Cell surface, Cell side) {
    const Cell beside = surface + side;
    if (voxels[beside + Up] != Material::Air) return CoverSteps;
    const Material support = voxels[beside];
    if (support == Material::Air || materialInfo(support).matter == Matter::Liquid) return 0;
    return (area.contains(beside) ? coverAt(chunk, beside - area.min) : coverAt(cover, beside)).steps;
}

void appendLips(FaceMesh& faces, const TerrainCover& cover, const ChunkCover& chunk,
                const Voxels& voxels, Bounds area) {
    // Fallout maps commonly fill a whole chunk at the same dose. Join those edge faces into strips.
    const SurfaceCover first = chunk.begin()->second;
    const bool uniform = chunk.size() >= ChunkSide && std::all_of(chunk.begin(), chunk.end(), [&](const auto& entry) {
        return entry.second.steps == first.steps && entry.second.material == first.material;
    });
    for (const auto& [index, deposit] : chunk) {
        const Cell local = coverOffset(index);
        const Cell surface = area.min + local;
        const Cell above = surface + Up;
        const Material support = voxels[surface];
        if (support == Material::Air || materialInfo(support).matter == Matter::Liquid || voxels[above] != Material::Air)
            continue;
        for (const Cell side : Sides) {
            const uint8_t bottom = lipBase(cover, chunk, voxels, area, surface, side);
            if (deposit.steps <= bottom) continue;
            const int axis = side.x ? 0 : 2;
            const int sign = side[axis];
            int length = 1;
            if (uniform) {
                const Cell along = axis == 0 ? Cell{0, 0, 1} : Cell{1, 0, 0};
                const auto continues = [&](Cell next) {
                    return area.contains(next) && coverAt(chunk, next - area.min).steps &&
                           voxels[next] != Material::Air && materialInfo(voxels[next]).matter != Matter::Liquid &&
                           voxels[next + Up] == Material::Air && lipBase(cover, chunk, voxels, area, next, side) == bottom;
                };
                if (continues(surface - along)) continue;
                while (continues(surface + along * length)) ++length;
            }
            const Cell air = local + Up;
            faces.insert(faces.end(), {int16_t(axis), int16_t(sign), int16_t(air[axis] + (sign > 0)),
                                      int16_t(air[(axis + 1) % 3]), int16_t(air[(axis + 2) % 3]),
                                      int16_t(axis == 0 ? 1 : length), int16_t(axis == 0 ? length : 1),
                                      int16_t(deposit.material), int16_t(coverFace(bottom, deposit.steps))});
        }
    }
}

} // namespace

FaceMesh meshTerrainChunk(const VoxelWorld& world, Cell key) {
    const Bounds area = chunkBounds(key);
    const Voxels voxels = sampleWorld(world, area.padded(1));
    const auto cover = world.cover.find(key);
    if (cover == world.cover.end() || cover->second.empty()) return meshFaces(voxels, area);
    FaceMesh faces = meshCoveredFaces(voxels, area, cover->second);
    appendLips(faces, world.cover, cover->second, voxels, area);
    return faces;
}

} // namespace derivean
