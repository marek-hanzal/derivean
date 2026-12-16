#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Authoritative finest surface voxel resolution in cells per meter:
// 4 -> 0.25 m voxels (4 m finest chunks, default), 8 -> 0.125 m voxels (2 m finest chunks).
// Changing this single constant updates chunk size, vertical voxel layer height, collision patch sizing,
// walking stair limits, geomorph radii, and Slang shader grid math automatically.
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
static_assert((smallestSurfaceChunkMeters & (smallestSurfaceChunkMeters - 1)) == 0);
static_assert(surfaceCellsPerMeter * smallestSurfaceChunkMeters == static_cast<int>(cellsPerSurfaceChunkSide));

inline constexpr int surfaceStreamAnchorStepMeters = 8;
static_assert(surfaceStreamAnchorStepMeters % (2 * smallestSurfaceChunkMeters) == 0);
// 4,194,304 m half-extent (~8,388 km tangent plane) covers the true curved horizon past 1,200 km altitude.
inline constexpr int outerSurfaceChartExtentMeters = static_cast<int>(1U << 22U);
// 4-chunk balanced ring per quadtree level maintains high angular detail all the way to the far horizon.
inline constexpr int surfaceRefinementRangeInChunks = 4;
// Keeps full fine voxel resolution within a generous radius around the observer on the ground.
inline constexpr int surfaceDetailClearanceMeters = 32;

// Distance from stream center at which 2*smallestSurfaceChunkMeters chunks stop subdividing into finest voxels.
[[nodiscard]] constexpr int computeFineVoxelRingExtentMeters(int cellsPerMeter) noexcept {
    return surfaceDetailClearanceMeters +
           surfaceRefinementRangeInChunks * (2 * computeSmallestSurfaceChunkMeters(cellsPerMeter));
}

// Minimum guaranteed horizontal distance from the player to the finest-voxel <-> continuous-heightfield border,
// accounting for half of surfaceStreamAnchorStepMeters anchor quantization.
[[nodiscard]] constexpr int computeGuaranteedFineVoxelReachMeters(int cellsPerMeter) noexcept {
    return computeFineVoxelRingExtentMeters(cellsPerMeter) - surfaceStreamAnchorStepMeters / 2;
}

// Continuous distance-based voxel-to-heightfield geomorph range strictly inside the finest voxel ring:
// at 0.25 m (4 cells/m): [30 m, 56 m] inside >= 60 m guaranteed fine-voxel reach;
// at 0.125 m (8 cells/m): [22 m, 42 m] inside >= 44 m guaranteed fine-voxel reach.
[[nodiscard]] constexpr float computeSurfaceGeomorphEndMeters(int cellsPerMeter) noexcept {
    return static_cast<float>(computeGuaranteedFineVoxelReachMeters(cellsPerMeter) -
                              computeSmallestSurfaceChunkMeters(cellsPerMeter));
}

[[nodiscard]] constexpr float computeSurfaceGeomorphStartMeters(int cellsPerMeter) noexcept {
    return static_cast<float>(computeGuaranteedFineVoxelReachMeters(cellsPerMeter) / 2);
}

inline constexpr int fineVoxelRingExtentMeters = computeFineVoxelRingExtentMeters(surfaceCellsPerMeter);
inline constexpr int guaranteedFineVoxelReachMeters = computeGuaranteedFineVoxelReachMeters(surfaceCellsPerMeter);
inline constexpr float surfaceGeomorphStartMeters = computeSurfaceGeomorphStartMeters(surfaceCellsPerMeter);
inline constexpr float surfaceGeomorphEndMeters = computeSurfaceGeomorphEndMeters(surfaceCellsPerMeter);
static_assert(surfaceGeomorphStartMeters > 0.0f && surfaceGeomorphStartMeters < surfaceGeomorphEndMeters);
static_assert(surfaceGeomorphEndMeters < static_cast<float>(guaranteedFineVoxelReachMeters));
static_assert(computeSurfaceGeomorphStartMeters(4) < computeSurfaceGeomorphEndMeters(4));
static_assert(computeSurfaceGeomorphEndMeters(4) < static_cast<float>(computeGuaranteedFineVoxelReachMeters(4)));
static_assert(computeSurfaceGeomorphStartMeters(8) < computeSurfaceGeomorphEndMeters(8));
static_assert(computeSurfaceGeomorphEndMeters(8) < static_cast<float>(computeGuaranteedFineVoxelReachMeters(8)));

inline constexpr std::uint8_t westCoarseEdge = 1U;
inline constexpr std::uint8_t eastCoarseEdge = 2U;
inline constexpr std::uint8_t northCoarseEdge = 4U;
inline constexpr std::uint8_t southCoarseEdge = 8U;

} // namespace derivean::engine::surfaceExplorer
