#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Finest surface voxels measure 0.125 m per edge (8 voxels per meter).
inline constexpr int surfaceCellsPerMeter = 8;
inline constexpr std::uint32_t cellsPerSurfaceChunkSide = 16U;
inline constexpr int smallestSurfaceChunkMeters = 2;
static_assert(cellsPerSurfaceChunkSide % smallestSurfaceChunkMeters == 0U);
static_assert(surfaceCellsPerMeter * smallestSurfaceChunkMeters == cellsPerSurfaceChunkSide);

inline constexpr int surfaceStreamAnchorStepMeters = 8;
// 4,194,304 m half-extent (~8,388 km tangent plane) covers the true curved horizon past 1,200 km altitude.
inline constexpr int outerSurfaceChartExtentMeters = static_cast<int>(1U << 22U);
// 4-chunk balanced ring per quadtree level maintains high angular detail all the way to the far horizon.
inline constexpr int surfaceRefinementRangeInChunks = 4;
// Keeps full 0.125 m voxel resolution within a generous radius around the observer on the ground.
inline constexpr int surfaceDetailClearanceMeters = 24;

inline constexpr std::uint8_t westCoarseEdge = 1U;
inline constexpr std::uint8_t eastCoarseEdge = 2U;
inline constexpr std::uint8_t northCoarseEdge = 4U;
inline constexpr std::uint8_t southCoarseEdge = 8U;

} // namespace derivean::engine::surfaceExplorer
