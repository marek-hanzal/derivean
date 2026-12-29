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

inline constexpr double bandBMinimumDistanceMeters = engine::threeBandTerrain::canonicalBandAMaximumDistanceMeters;
inline constexpr double bandBNearTransitionEndMeters = engine::threeBandTerrain::canonicalBandBNearTransitionEndMeters;
inline constexpr double bandBFarTransitionStartMeters =
    engine::threeBandTerrain::canonicalBandBFarTransitionStartMeters;
inline constexpr double bandBMaximumHalfExtentMeters = engine::threeBandTerrain::canonicalBandBMaximumDistanceMeters;
inline constexpr double bandCInnerHalfExtentMeters = engine::threeBandTerrain::canonicalBandCInnerHalfExtentMeters;
inline constexpr double bandCOuterHalfExtentMeters = engine::threeBandTerrain::canonicalBandCOuterHalfExtentMeters;
inline constexpr double bandCRingCenterSnapMeters = bandCInnerHalfExtentMeters;
inline constexpr double bandCSamplingFilterWidthMeters = bandBMinimumDistanceMeters;

inline constexpr std::uint32_t bandBGridPointsPerSide = 17U;
inline constexpr std::uint32_t bandBMinimumChunkEdgeMeters = 64U;
inline constexpr std::uint32_t bandBMaximumChunkEdgeMeters = 32'768U;
inline constexpr std::uint32_t bandBWarmupBuildBudgetPerFrame = 24U;
inline constexpr std::uint32_t bandBSteadyBuildBudgetPerFrame = 8U;
inline constexpr std::size_t bandBMaximumCachedTiles = 1'024U;
inline constexpr std::uint32_t bandBMaximumShellBlocks = 1'024U;
inline constexpr std::uint32_t bandBInvalidShellBlockIndex = 0xFFFFFFFFU;

inline constexpr std::uint32_t bandCPyramidBaseGridSize = 128U;
inline constexpr std::uint32_t bandCInnerEdgeSubdivisions = 128U;
inline constexpr std::uint32_t bandCRadialRingCount = 24U;
inline constexpr double bandCMaximumRingReanchorDriftMeters = 32'768.0;
inline constexpr double bandCSolarRefreshCosineThreshold = 0.9994;

} // namespace derivean::render::world
