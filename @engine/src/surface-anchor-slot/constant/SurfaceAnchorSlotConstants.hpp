#pragma once

#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot {

// Scale-band radius envelopes (meters) for the universal scale-invariant SurfaceAnchorSlot contract.
// Reference: Paris, Galin, Peytavie, Guerin, & Gain (2019), ACM TOG 38(6) (docs/credits.md).
inline constexpr float surfaceAnchorMicroMinimumRadiusMeters = 0.10f;
inline constexpr float surfaceAnchorMicroMaximumRadiusMeters = 2.00f;
inline constexpr float surfaceAnchorMediumMinimumRadiusMeters = 2.00f;
inline constexpr float surfaceAnchorMediumMaximumRadiusMeters = 50.00f;
inline constexpr float surfaceAnchorMacroMinimumRadiusMeters = 50.00f;
inline constexpr float surfaceAnchorMacroMaximumRadiusMeters = 1'000.00f;

// World-locked lattice cell spacing per scale band (strictly flat queries, zero deep mutable trees).
inline constexpr double surfaceAnchorMicroCellSpacingMeters = 1.20;
inline constexpr double surfaceAnchorMediumCellSpacingMeters = 18.00;
inline constexpr double surfaceAnchorMacroCellSpacingMeters = 240.00;

// Maximum flat slot budget per spatial query and deterministic search bounds.
inline constexpr std::uint32_t defaultMaximumSurfaceAnchorSlotsPerQuery = 128U;
inline constexpr std::uint32_t absoluteMaximumSurfaceAnchorSlotsPerQuery = 512U;
inline constexpr int maximumSurfaceAnchorLatticeSearchRadiusCells = 6;

// Physical gating thresholds for safe-zone clutter placement and natural visual rest suppression.
inline constexpr double surfaceAnchorMaximumClastSlopeTangent = 0.72;
inline constexpr double surfaceAnchorMaximumClastEscarpmentRimWeight = 0.45;
inline constexpr double surfaceAnchorMaximumClastConvexCurvature = 0.35;
inline constexpr double surfaceAnchorMaximumClastWaterDepthMeters = 0.75;
inline constexpr double surfaceAnchorElevatedNaturalRestThreshold = 0.65;
inline constexpr double surfaceAnchorClastNaturalRestCutoff = 0.78;
inline constexpr double surfaceAnchorCarvingNaturalRestCutoff = 0.72;

// World-locked natural rest wavelengths (meters) shared between CPU anchor slots and GPU SDF/surfel evaluators.
inline constexpr double surfaceAnchorNaturalRestPrimaryWavelengthMeters = 42.0;
inline constexpr double surfaceAnchorNaturalRestSecondaryWavelengthMeters = 19.0;

// Deterministic domain salts for world-locked cell hashing and GPU-matched 32-bit PCG natural rest fields.
inline constexpr std::uint64_t surfaceAnchorCellSeedSalt = 0x534C4F54414E4348ULL;
inline constexpr std::uint32_t surfaceAnchorNaturalRestPrimarySalt32 = 0x52455354U;
inline constexpr std::uint32_t surfaceAnchorNaturalRestSecondarySalt32 = 0x52455332U;
inline constexpr std::uint64_t surfaceAnchorMicroFissureSalt = 0x464953535645494EULL;
inline constexpr std::uint64_t surfaceAnchorNaturalArchSalt = 0x415243485350414EULL;

} // namespace derivean::engine::surfaceAnchorSlot
