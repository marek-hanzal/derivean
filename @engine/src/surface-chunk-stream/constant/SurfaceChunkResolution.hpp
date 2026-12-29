#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Authoritative finest surface voxel resolution in cells per meter:
// 4 -> 0.25 m voxels (4 m finest chunks, default), 8 -> 0.125 m voxels (2 m finest chunks).
// Changing this single constant updates chunk size, vertical voxel layer height, collision patch sizing,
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
// 4-chunk fine ring preserves full 4 m / 8 m near-field detail around the observer on the ground.
inline constexpr int surfaceRefinementRangeInChunks = 4;
// Compact 2-chunk ring on mid/far levels keeps Band B and total quadtree leaves tight without sacrificing crispness.
inline constexpr int surfaceFarRefinementRangeInChunks = 2;
// Keeps full fine surface resolution within a generous radius around the observer on the ground.
inline constexpr int surfaceDetailClearanceMeters = 32;
// 25% radial merge hysteresis prevents split/merge oscillation during hover and flight over terrain relief.
inline constexpr double surfaceChunkMergeHysteresisScale = 1.25;
// Stop refining quadtree nodes past 72 km because Band C owns the curved horizon beyond 60..65.5 km (+20% hysteresis).
inline constexpr double surfaceQuadtreeMaximumRefinementDistanceMeters = 72'000.0;
// Keep >= 32,768 m nodes overlapping Band C's aligned 65,536 m inner square (+16,384 m snap margin) split to 16,384 m
// so zero quadtree leaf tiles straddle the Band B <-> Band C perimeter.
inline constexpr int surfaceBandCPerimeterAlignmentEdgeMeters = 32'768;
inline constexpr double surfaceBandCPerimeterAlignmentHalfExtentMeters = 81'920.0;
// Band C owns the far curved horizon, so outer chunks beyond 72 km do not need forced 262 km subdivision.
inline constexpr int maximumSurfaceChunkEdgeMeters = outerSurfaceChartExtentMeters;

[[nodiscard]] constexpr double computeSurfaceChunkSplitRadiusMeters(int edgeMeters) noexcept {
    const int rangeInChunks = edgeMeters <= 2 * smallestSurfaceChunkMeters
                                  ? surfaceRefinementRangeInChunks
                                  : (edgeMeters <= 4 * smallestSurfaceChunkMeters
                                         ? (surfaceRefinementRangeInChunks - 1)
                                         : surfaceFarRefinementRangeInChunks);
    const double rawRadiusMeters = static_cast<double>(surfaceDetailClearanceMeters) +
                                   static_cast<double>(rangeInChunks) * static_cast<double>(edgeMeters);
    return rawRadiusMeters < surfaceQuadtreeMaximumRefinementDistanceMeters
               ? rawRadiusMeters
               : surfaceQuadtreeMaximumRefinementDistanceMeters;
}

inline constexpr std::uint8_t westCoarseEdge = 1U;
inline constexpr std::uint8_t eastCoarseEdge = 2U;
inline constexpr std::uint8_t northCoarseEdge = 4U;
inline constexpr std::uint8_t southCoarseEdge = 8U;

} // namespace derivean::engine::surfaceExplorer
