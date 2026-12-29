#pragma once

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Band A -> Band B -> Band C transition distances reference the single canonical @engine owner
// (ThreeBandTerrainBoundaryConstants.hpp) and stay in compile-time lockstep with VolumetricTerrainConstants.
static_assert(engine::threeBandTerrain::canonicalBandAMaximumDistanceMeters ==
              engine::surfaceVolumetricTerrain::volumetricTerrainCutoffRadiusMeters);

inline constexpr double bandAMaximumDistanceMeters = engine::threeBandTerrain::canonicalBandAMaximumDistanceMeters;
inline constexpr double bandBMinimumDistanceMeters = engine::threeBandTerrain::canonicalBandAMaximumDistanceMeters;
inline constexpr double bandBNearTransitionEndMeters = engine::threeBandTerrain::canonicalBandBNearTransitionEndMeters;
inline constexpr double bandBFarTransitionStartMeters =
    engine::threeBandTerrain::canonicalBandBFarTransitionStartMeters;
inline constexpr double bandBMaximumHalfExtentMeters = engine::threeBandTerrain::canonicalBandBMaximumDistanceMeters;
inline constexpr double bandCInnerHalfExtentMeters = engine::threeBandTerrain::canonicalBandCInnerHalfExtentMeters;
inline constexpr double bandCOuterHalfExtentMeters = engine::threeBandTerrain::canonicalBandCOuterHalfExtentMeters;
// Quadtree-aligned Band C inner square half-extent (65,536 m >= 60,000 m) and center snap (16,384 m) ensure zero
// quadtree leaf tiles straddle the Band B <-> Band C perimeter while +/-12 km drift provides 20% ring hysteresis.
inline constexpr double bandCAlignedInnerHalfExtentMeters = 65'536.0;
inline constexpr double bandCRingCenterSnapMeters = 16'384.0;
inline constexpr double bandCSamplingFilterWidthMeters = bandBMinimumDistanceMeters;

inline constexpr std::uint32_t bandBGridPointsPerSide = 17U;
// Allow Band B to cover down to 4 m tiles so progressive Band A handoff has zero black holes while bricks bake.
inline constexpr std::uint32_t bandBMinimumChunkEdgeMeters = 4U;
inline constexpr std::uint32_t bandBMaximumChunkEdgeMeters = 65'536U;
inline constexpr std::uint32_t bandBWarmupBuildBudgetPerFrame = 48U;
inline constexpr std::uint32_t bandBSteadyBuildBudgetPerFrame = 16U;
inline constexpr std::size_t bandBMaximumCachedTiles = 1'536U;
inline constexpr std::uint32_t bandBMaximumShellBlocks = 1'024U;
inline constexpr std::uint32_t bandBInvalidShellBlockIndex = 0xFFFFFFFFU;

inline constexpr std::uint32_t bandCPyramidBaseGridSize = 128U;
inline constexpr std::uint32_t bandCInnerEdgeSubdivisions = 128U;
inline constexpr std::uint32_t bandCRadialRingCount = 28U;
inline constexpr double bandCMaximumRingReanchorDriftMeters = 12'000.0;
inline constexpr double bandCSolarRefreshCosineThreshold = 0.9994;

} // namespace derivean::render::world
