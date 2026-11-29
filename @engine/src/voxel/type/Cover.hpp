#pragma once

#include "voxel/constant/Materials.hpp"
#include "voxel/type/Grid.hpp"

#include <unordered_map>

namespace derivean {

inline constexpr int CoverSteps = 16;
inline constexpr double CoverStepHeight = double(VoxelSize) / CoverSteps;

struct SurfaceCover {
    Material material{Material::Air};
    uint8_t steps{};
};

// Only partly filled voxels are stored here, by the solid cell supporting each cover.
using ChunkCover = std::unordered_map<uint16_t, SurfaceCover>;
using TerrainCover = std::unordered_map<Cell, ChunkCover, CellHash>;

static_assert(ChunkSide * ChunkSide * ChunkSide <= 65536);

constexpr uint16_t coverIndex(Cell local) {
    return uint16_t((local.y * ChunkSide + local.z) * ChunkSide + local.x);
}

constexpr Cell coverOffset(uint16_t index) {
    return {index % ChunkSide, index / (ChunkSide * ChunkSide), (index / ChunkSide) % ChunkSide};
}

inline SurfaceCover coverAt(const ChunkCover& cover, Cell local) {
    const auto found = cover.find(coverIndex(local));
    return found == cover.end() ? SurfaceCover{} : found->second;
}

SurfaceCover coverAt(const TerrainCover& cover, Cell surface);
void setCover(TerrainCover& cover, Cell surface, SurfaceCover deposit);

} // namespace derivean
