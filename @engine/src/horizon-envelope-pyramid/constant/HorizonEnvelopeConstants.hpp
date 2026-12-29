#pragma once

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"

#include <cstdint>

namespace derivean::engine::horizonEnvelopePyramid {

// Band C (65,536..262,144 m) curved spherical horizon envelope pyramid defaults in SI units.
inline constexpr double defaultHorizonInnerRadiusMeters = threeBandTerrain::canonicalBandCInnerHalfExtentMeters;
inline constexpr double defaultHorizonOuterRadiusMeters = threeBandTerrain::canonicalBandCOuterHalfExtentMeters;
inline constexpr double defaultPlanetaryReferenceRadiusMeters = 6371000.0;
inline constexpr std::uint32_t defaultHorizonAzimuthSectorCount = 32U;
inline constexpr double defaultSolarDiscAngularRadiusRadians = 0.00465;

// Relief-span thresholds transitioning dominant cell height from area mean to ridge/trough envelope preservation.
inline constexpr double ridgeProminenceBlendStartMeters = 15.0;
inline constexpr double ridgeProminenceBlendEndMeters = 120.0;

} // namespace derivean::engine::horizonEnvelopePyramid
