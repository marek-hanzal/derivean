#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Band A -> Band B handoff matches VolumetricTerrain's 3,072 m reach; Band B -> Band C handoff sits on an exact
// power-of-two quadtree boundary (65,536 m) and Band C extends across 65.5..262.1 km with zero straddling chunks.
inline constexpr double bandBMinimumDistanceMeters =
    engine::surfaceVolumetricTerrain::volumetricTerrainCutoffRadiusMeters;
inline constexpr double bandBMaximumHalfExtentMeters = 65'536.0;
inline constexpr double bandCInnerHalfExtentMeters = 65'536.0;
inline constexpr double bandCOuterHalfExtentMeters = 262'144.0;
inline constexpr double bandCRingCenterSnapMeters = 65'536.0;
inline constexpr double bandCSamplingFilterWidthMeters = 3'072.0;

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
