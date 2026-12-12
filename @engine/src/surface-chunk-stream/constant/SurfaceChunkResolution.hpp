#pragma once

#include "world-voxel/constant/VoxelSize.hpp"

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

inline constexpr std::uint32_t cellsPerSurfaceChunkSide = 16U;
inline constexpr int smallestSurfaceChunkMeters = 2;
static_assert(cellsPerSurfaceChunkSide % smallestSurfaceChunkMeters == 0U);
inline constexpr int surfaceCellsPerMeter = world::voxelsPerMeter;
static_assert(surfaceCellsPerMeter * smallestSurfaceChunkMeters == cellsPerSurfaceChunkSide);
inline constexpr int surfaceStreamAnchorStepMeters = 8;
inline constexpr int outerSurfaceChartExtentMeters = static_cast<int>(1U << 21U);
inline constexpr int surfaceRefinementRangeInChunks = 4;
// Match the 36 m full-detail radius of ancient/original at the smallest level.
// The parent of the 2 m finest tile splits inside 20 + 4 × 4 m.
inline constexpr int surfaceDetailClearanceMeters = 20;

inline constexpr std::uint8_t westCoarseEdge = 1U;
inline constexpr std::uint8_t eastCoarseEdge = 2U;
inline constexpr std::uint8_t northCoarseEdge = 4U;
inline constexpr std::uint8_t southCoarseEdge = 8U;

} // namespace derivean::engine::surfaceExplorer
