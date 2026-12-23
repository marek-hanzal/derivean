#pragma once

#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-cache/schema/VoxelWaterCellState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

inline constexpr int voxelWaterPaddedGridSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide) + 2;
inline constexpr std::size_t voxelWaterPaddedCellCount =
    static_cast<std::size_t>(voxelWaterPaddedGridSide * voxelWaterPaddedGridSide);

[[nodiscard]] constexpr std::size_t voxelWaterPaddedCellIndex(int columnIndex, int rowIndex) noexcept {
    return static_cast<std::size_t>(rowIndex + 1) * static_cast<std::size_t>(voxelWaterPaddedGridSide) +
           static_cast<std::size_t>(columnIndex + 1);
}

// Emits greedy-merged 4-word translucent vertical water voxel walls across interior wave steps and owned
// same-LOD chunk borders, collapsing smoothly to zero height at geomorphEnd.
void appendGreedyVoxelWaterWalls(std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                 const std::array<VoxelWaterCellState, voxelWaterPaddedCellCount>& paddedCellGrid,
                                 const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                 const SurfaceChunkContinuousGrid& waterContinuousGrid, double planetRadiusMeters,
                                 bool anyInteriorLiquidWater);

} // namespace derivean::render::world
