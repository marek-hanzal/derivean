#pragma once

#include <cstdint>

namespace derivean::engine::breaklineMeshlets {

// Maximum authoritative stratigraphic horizons packed into one GPU-aligned shell block.
inline constexpr std::uint32_t maximumStratigraphicShellHorizons = 16U;

// Canonical Band B mesoscale relief spacing and band transition distances in meters.
inline constexpr double defaultMesoscaleTileSpacingMeters = 16.0;
inline constexpr float defaultBandAMaximumDistanceMeters = 3000.0f;
inline constexpr float defaultBandBNearTransitionEndMeters = 3300.0f;
inline constexpr float defaultBandBFarTransitionStartMeters = 54000.0f;
inline constexpr float defaultBandBMaximumDistanceMeters = 60000.0f;

// Garland and Heckbert (1997, section 5) perpendicular boundary and discontinuity crease penalty weights.
inline constexpr double defaultBreaklineQuadricPenaltyWeight = 1000.0;
inline constexpr double defaultBoundaryQuadricPenaltyWeight = 10000.0;

// Geometric validity and numerical stability thresholds.
inline constexpr double minimumValidPlanformTriangleAreaSquareMeters = 1.0e-4;
inline constexpr double minimumQuadricMatrixDeterminant = 1.0e-12;
inline constexpr double maximumSafeBreaklineSnapFraction = 0.50;

} // namespace derivean::engine::breaklineMeshlets
