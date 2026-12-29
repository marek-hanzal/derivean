#pragma once

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"

#include <cstdint>

namespace derivean::engine::analyticalContouring {

// Analytical plane-intersection tolerances and Band A (0..3,072 m) brick sizing defaults.
inline constexpr double minimumAnalyticalPlaneNormalLengthSquared = 1.0e-12;
inline constexpr double minimumAnalyticalSegmentSlope = 1.0e-14;
inline constexpr double analyticalIntervalMergeTolerance = 1.0e-12;
inline constexpr double analyticalBoundaryEpsilonMeters = 1.0e-11;
inline constexpr double defaultBandAMaximumReachMeters = threeBandTerrain::canonicalBandAMaximumDistanceMeters;
inline constexpr std::uint32_t defaultAnalyticalBrickCellSide = 16U;
inline constexpr std::uint32_t defaultAnalyticalBrickGhostMargin = 1U;

} // namespace derivean::engine::analyticalContouring
