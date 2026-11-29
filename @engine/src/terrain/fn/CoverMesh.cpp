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
    if (support == Material::Air || support == Material::Water) return 0;
    const SurfaceCover neighbor = area.contains(beside) ? coverAt(chunk, beside - area.min) : coverAt(cover, beside);
    if (!neighbor.steps || !coverSupportedBy(support, neighbor.material)) return 0;
    return neighbor.steps;
}

void appendLips(FaceMesh& faces, const TerrainCover& cover, const ChunkCover& chunk,
                const Voxels& voxels, Bounds area) {
    // Fallout maps commonly fill a whole chunk at the same dose. Join those edge faces into strips.
    const SurfaceCover first = chunk.begin()->second;
    const int16_t firstWord = packCoverMaterialWord(first);
    const bool uniform = chunk.size() >= ChunkSide && std::all_of(chunk.begin(), chunk.end(), [&](const auto& entry) {
        return entry.second.steps == first.steps && packCoverMaterialWord(entry.second) == firstWord;
    });
    for (const auto& [index, deposit] : chunk) {
        const Cell local = coverOffset(index);
        const Cell surface = area.min + local;
        const Cell above = surface + Up;
        const Material support = voxels[surface];
        if (!coverSupportedBy(support, deposit.material) || voxels[above] != Material::Air)
            continue;
        const int16_t matWord = packCoverMaterialWord(deposit);
        for (const Cell side : Sides) {
            const uint8_t bottom = lipBase(cover, chunk, voxels, area, surface, side);
            if (deposit.steps <= bottom) continue;
            const int axis = side.x ? 0 : 2;
            const int sign = side[axis];
            int length = 1;
            if (uniform) {
                const Cell along = axis == 0 ? Cell{0, 0, 1} : Cell{1, 0, 0};
                const auto continues = [&](Cell next) {
                    if (!area.contains(next)) return false;
                    const Cell nextLocal = next - area.min;
                    const SurfaceCover nextCover = coverAt(chunk, nextLocal);
                    return nextCover.steps && packCoverMaterialWord(nextCover) == matWord &&
                           coverSupportedBy(voxels[next], nextCover.material) &&
                           voxels[next + Up] == Material::Air && lipBase(cover, chunk, voxels, area, next, side) == bottom;
                };
                if (continues(surface - along)) continue;
                while (continues(surface + along * length)) ++length;
            }
            const Cell air = local + Up;
            // Subtle bottom-crease AO on cover side lips where the step meets the supporting floor.
            const uint8_t lipOcc = (axis == 0) ? 0x11 : 0x05;
            faces.insert(faces.end(), {int16_t(axis), int16_t(sign), int16_t(air[axis] + (sign > 0)),
                                      int16_t(air[(axis + 1) % 3]), int16_t(air[(axis + 2) % 3]),
                                      int16_t(axis == 0 ? 1 : length), int16_t(axis == 0 ? length : 1),
                                      matWord,
                                      int16_t(coverFace(bottom, deposit.steps) | lipOcc)});
        }
    }
}

} // namespace

FaceMesh meshTerrainChunk(const VoxelWorld& world, Cell key) {
    const Bounds area = chunkBounds(key);
    const Voxels voxels = sampleWorld(world, area.padded(1));
    const auto cover = world.cover.find(key);
    const auto thermIt = world.thermal.find(key);
    const ChunkThermal* thermal = (thermIt != world.thermal.end() && !thermIt->second.empty()) ? &thermIt->second : nullptr;
    if (cover == world.cover.end() || cover->second.empty()) {
        return thermal ? meshThermalFaces(voxels, area, *thermal) : meshFaces(voxels, area);
    }
    FaceMesh faces = meshCoveredFaces(voxels, area, cover->second, thermal);
    appendLips(faces, world.cover, cover->second, voxels, area);
    return faces;
}

} // namespace derivean
