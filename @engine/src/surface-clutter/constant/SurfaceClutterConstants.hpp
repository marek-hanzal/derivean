#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceClutter {

// Authoritative physical surface-clutter (boulders, talus blocks, river cobbles, cliff slabs, and rooted pebble
// clusters) archetype counts, tile dimensions, visibility bands, burial fractions, and Jolt collision thresholds.
inline constexpr std::uint32_t surfaceClutterArchetypeCount = 16U;
inline constexpr std::uint32_t surfaceClutterLevelOfDetailCount = 3U;

// Archetype family buckets (4 deterministic variants per family):
//   0..3   : angular talus & frost-shattered cliff blocks
//   4..7   : water-worn river & coastal shingle cobbles
//   8..11  : stratified angular bedrock slabs & desert lag plates
//   12..15 : multi-stone rooted scree & pebble clusters (4-5 clasts fused per instance)
inline constexpr std::uint32_t surfaceClutterTalusBlockBaseArchetype = 0U;
inline constexpr std::uint32_t surfaceClutterWaterCobbleBaseArchetype = 4U;
inline constexpr std::uint32_t surfaceClutterCliffSlabBaseArchetype = 8U;
inline constexpr std::uint32_t surfaceClutterPebbleClusterBaseArchetype = 12U;
inline constexpr std::uint32_t surfaceClutterVariantsPerFamily = 4U;

inline constexpr std::uint8_t surfaceClutterNearDetailTier = 0U;
inline constexpr std::uint8_t surfaceClutterMacroBoulderTier = 1U;
inline constexpr std::array<double, 2U> surfaceClutterTileSizesMeters{16.0, 32.0};
inline constexpr std::array<double, 2U> surfaceClutterVisibilityRadiiMeters{64.0, 216.0};
inline constexpr std::array<std::uint32_t, 2U> surfaceClutterMaximumInstancesPerTile{72U, 48U};

// Distance thresholds transitioning each clutter instance from LOD0 -> LOD1 -> LOD2 on CPU draw binning.
inline constexpr double surfaceClutterLevelOfDetailZeroMaximumDistanceMeters = 28.0;
inline constexpr double surfaceClutterLevelOfDetailOneMaximumDistanceMeters = 96.0;

// Physical grounding, slope-repose, thermal, and Jolt boulder collision gates.
inline constexpr double surfaceClutterMinimumBurialFraction = 0.22;
inline constexpr double surfaceClutterMaximumBurialFraction = 0.34;
inline constexpr double surfaceClutterMaximumSlopeGradient = 0.90;
inline constexpr double surfaceClutterMoltenTemperatureCeilingKelvin = 950.0;
inline constexpr double surfaceClutterMoltenLiquidFractionCeiling = 0.05;
inline constexpr double surfaceClutterSubmergedWaterDepthCeilingMeters = 1.40;
inline constexpr double surfaceClutterCollisionMinimumRadiusMeters = 0.80;
inline constexpr int surfaceClutterCollisionNeighborhoodReachTiles = 1;

inline constexpr std::size_t surfaceClutterCacheMaximumResidentTiles = 384U;
inline constexpr std::uint32_t surfaceClutterMaximumAsynchronousBuildsPerFrame = 8U;

} // namespace derivean::engine::surfaceClutter
