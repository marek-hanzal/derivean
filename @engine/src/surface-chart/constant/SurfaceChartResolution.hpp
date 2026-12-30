#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Authoritative finest surface voxel resolution in cells per meter:
// 4 -> 0.25 m voxels (4 m finest chart cell), 8 -> 0.125 m voxels.
// Changing this single constant updates vertical voxel layer height, collision patch sizing,
// walking stair limits, and Slang shader grid math automatically.
inline constexpr int surfaceCellsPerMeter = 4;
inline constexpr std::uint32_t cellsPerSurfaceChunkSide = 16U;

[[nodiscard]] constexpr double computeSurfaceVoxelSizeMeters(int cellsPerMeter) noexcept {
    return 1.0 / static_cast<double>(cellsPerMeter);
}

[[nodiscard]] constexpr int computeSmallestSurfaceChunkMeters(int cellsPerMeter) noexcept {
    return static_cast<int>(cellsPerSurfaceChunkSide) / cellsPerMeter;
}

inline constexpr double surfaceVoxelSizeMeters = computeSurfaceVoxelSizeMeters(surfaceCellsPerMeter);
inline constexpr int smallestSurfaceChunkMeters = computeSmallestSurfaceChunkMeters(surfaceCellsPerMeter);
static_assert(surfaceCellsPerMeter > 0);
static_assert(cellsPerSurfaceChunkSide % static_cast<std::uint32_t>(surfaceCellsPerMeter) == 0U);
static_assert(smallestSurfaceChunkMeters > 0);
static_assert((static_cast<unsigned>(smallestSurfaceChunkMeters) &
               (static_cast<unsigned>(smallestSurfaceChunkMeters) - 1U)) == 0U);
static_assert(surfaceCellsPerMeter * smallestSurfaceChunkMeters == static_cast<int>(cellsPerSurfaceChunkSide));

inline constexpr int surfaceStreamAnchorStepMeters = 8;
static_assert(surfaceStreamAnchorStepMeters % (2 * smallestSurfaceChunkMeters) == 0);
// 4,194,304 m half-extent (~8,388 km tangent plane) covers the true curved horizon past 1,200 km altitude.
inline constexpr int outerSurfaceChartExtentMeters = static_cast<int>(1U << 22U);
inline constexpr double canonicalBandAMaximumDistanceMeters = 1'024.0;

} // namespace derivean::engine::surfaceExplorer
