#pragma once

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"

#include <cstdint>

namespace derivean::engine::breaklineMeshlets {

// Maximum authoritative stratigraphic horizons packed into one GPU-aligned shell block.
inline constexpr std::uint32_t maximumStratigraphicShellHorizons = 16U;

// Bitmask flag in CompiledStratigraphicShellBlock::blockFlags: when set, joint cleavage modulation perturbs shading
// normals only and adds zero geometric raymarch recession depth beyond authoritative eroded relief.
inline constexpr std::uint32_t stratigraphicShellBlockFlagShadingOnlyCleavageNormals = 1U << 0U;

// Canonical Band B mesoscale relief spacing and band transition distances in meters (3,072..65,536 m).
inline constexpr double defaultMesoscaleTileSpacingMeters = 16.0;
inline constexpr float defaultBandAMaximumDistanceMeters =
    static_cast<float>(threeBandTerrain::canonicalBandAMaximumDistanceMeters);
inline constexpr float defaultBandBNearTransitionEndMeters =
    static_cast<float>(threeBandTerrain::canonicalBandBNearTransitionEndMeters);
inline constexpr float defaultBandBFarTransitionStartMeters =
    static_cast<float>(threeBandTerrain::canonicalBandBFarTransitionStartMeters);
inline constexpr float defaultBandBMaximumDistanceMeters =
    static_cast<float>(threeBandTerrain::canonicalBandBMaximumDistanceMeters);

// Garland and Heckbert (1997, section 5) perpendicular boundary and discontinuity crease penalty weights.
inline constexpr double defaultBreaklineQuadricPenaltyWeight = 1000.0;
inline constexpr double defaultBoundaryQuadricPenaltyWeight = 10000.0;

// Geometric validity and numerical stability thresholds.
inline constexpr double minimumValidPlanformTriangleAreaSquareMeters = 1.0e-4;
inline constexpr double minimumQuadricMatrixDeterminant = 1.0e-12;
inline constexpr double maximumSafeBreaklineSnapFraction = 0.50;

} // namespace derivean::engine::breaklineMeshlets
