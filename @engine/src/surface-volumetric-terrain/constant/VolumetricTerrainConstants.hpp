#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Sparse 3D volumetric brick hierarchy constants: 16^3 interior dual cells with a 1-cell 3D ghost apron (18^3 sampled
// cells, 19^3 sampled corners) across LOD 0 (4 m / 0.25 m voxels) through LOD 6 (256 m / 16.0 m voxels) out to 3,072 m.
inline constexpr std::uint32_t volumetricBrickCellsPerSide = 16U;
inline constexpr std::uint32_t volumetricBrickApronCells = 1U;
inline constexpr std::uint32_t volumetricBrickSampledCellsPerSide =
    volumetricBrickCellsPerSide + 2U * volumetricBrickApronCells;
inline constexpr std::uint32_t volumetricBrickSampledCornersPerSide = volumetricBrickSampledCellsPerSide + 1U;

// Dual Contouring cells 0 and 16 span [corner 0, corner 1] and [corner 16, corner 17]; offsetting primal horizontal
// corners by (apron - 0.5) * h centers Cell 0 on originMeters and Cell 16 on originMeters + edge, eliminating the
// -0.5 * h overhang across LOD rings and Band A <-> Band B borders while keeping same-LOD shared cells bit-identical.
[[nodiscard]] constexpr double computeVolumetricHorizontalCornerOriginOffsetMeters(double voxelSpacingMeters) noexcept {
    return (static_cast<double>(volumetricBrickApronCells) - 0.5) * voxelSpacingMeters;
}

// Coarse anchor grid sampling PlanetarySurfaceRelief once every 4 voxels (1.0 m at LOD 0, up to 32.0 m at LOD 5) with
// one anchor ring outside the brick on every side (7 x 7 = 49 anchors per tile) for bit-exact shared seam stencils.
inline constexpr std::uint32_t volumetricColumnAnchorStrideVoxels = 4U;
inline constexpr std::uint32_t volumetricColumnAnchorIntervalsPerBrick =
    volumetricBrickCellsPerSide / volumetricColumnAnchorStrideVoxels;
inline constexpr std::uint32_t volumetricColumnAnchorBorderRings = 1U;
inline constexpr std::uint32_t volumetricColumnAnchorCountPerSide =
    volumetricColumnAnchorIntervalsPerBrick + 2U * volumetricColumnAnchorBorderRings + 1U;

inline constexpr std::uint32_t volumetricMinimumBrickEdgeMeters = 4U;
inline constexpr std::uint32_t volumetricMaximumBrickEdgeMeters = 256U;
inline constexpr double volumetricTerrainCutoffRadiusMeters = 1'024.0;

// Pure deterministic observer-independent LOD sculpting weight: uniform 1.0 across all Band A volumetric bricks
// (4..256 m) for zero cross-LOD geometric steps, dropping cleanly to 0.0 beyond the 3 km Band A -> Band B boundary.
[[nodiscard]] constexpr double computeVolumetricLevelOfDetailSculptingWeight(std::uint32_t brickEdgeMeters) noexcept {
    return brickEdgeMeters <= volumetricMaximumBrickEdgeMeters ? 1.0 : 0.0;
}

// Conservative vertical envelope padding around solidBedElevationMeters for O(1) vertical brick slab culling.
inline constexpr double volumetricMaximumUndercutMarginMeters = 10.5;
inline constexpr double volumetricMaximumOverhangAndSnowMarginMeters = 12.0;

// Dual Contouring Hermite normal step and fast O(1) trilinear volumetric ambient occlusion probe configuration.
inline constexpr double volumetricNormalFiniteDifferenceFraction = 0.08;
inline constexpr double volumetricMinimumNormalFiniteDifferenceMeters = 0.015;
inline constexpr double volumetricMaximumNormalFiniteDifferenceMeters = 0.25;
inline constexpr std::size_t volumetricAmbientOcclusionRayCount = 12U;
inline constexpr double volumetricCreaseSplitAngleDegrees = 48.0;

// Resident brick cache and progressive streaming budget defaults (sized for 0..3 km Band A coverage).
inline constexpr std::size_t volumetricCacheMaximumResidentBricks = 4'096U;
inline constexpr std::uint32_t volumetricMaximumAsynchronousBuildsPerFrame = 20U;
inline constexpr double volumetricCollisionSelectionRadiusMeters = 24.0;
inline constexpr std::uint32_t volumetricMaximumCollisionBrickEdgeMeters = 8U;

// Authoritative per-vertex 3D matter class identifiers (4-bit packed 0..12 for Pillar C GPU vertex streaming).
inline constexpr std::uint8_t volumetricMatterIgneousGranite = 0U;
inline constexpr std::uint8_t volumetricMatterSandstoneSedimentary = 1U;
inline constexpr std::uint8_t volumetricMatterMaficCrystalline = 2U;
inline constexpr std::uint8_t volumetricMatterCarbonateLimestone = 3U;
inline constexpr std::uint8_t volumetricMatterShaleFine = 4U;
inline constexpr std::uint8_t volumetricMatterEvaporiteSalt = 5U;
inline constexpr std::uint8_t volumetricMatterTalusScree = 6U;
inline constexpr std::uint8_t volumetricMatterSoilClayLoam = 7U;
inline constexpr std::uint8_t volumetricMatterSandAeolian = 8U;
inline constexpr std::uint8_t volumetricMatterOrganicTurfMoss = 9U;
inline constexpr std::uint8_t volumetricMatterSnowFirn = 10U;
inline constexpr std::uint8_t volumetricMatterGlacialBlueIce = 11U;
inline constexpr std::uint8_t volumetricMatterMoltenSilicateCrust = 12U;

// Physical slope, angle-of-repose, and cryosphere bounds
// (Selby 1993; Roering, Kirchner & Dietrich 1999; Wiscombe & Warren 1980; Warren 1982; Kokaly et al. 2017;
// docs/credits.md).
inline constexpr double volumetricBedrockOverhangLowerSlope = 0.42;
inline constexpr double volumetricBedrockOverhangUpperSlope = 0.82;
inline constexpr double volumetricBedrockOutcropLowerSlope = 0.36;
inline constexpr double volumetricBedrockOutcropUpperSlope = 0.66;

inline constexpr double volumetricTalusReposeLowerGradient = 0.48;
inline constexpr double volumetricTalusReposeUpperGradient = 0.90;
inline constexpr double volumetricMaximumTalusReliefMeters = 0.35;

inline constexpr double volumetricMaximumClaySoilThicknessMeters = 2.40;
inline constexpr double volumetricSoilSheddingLowerSlope = 0.38;
inline constexpr double volumetricSoilSheddingUpperSlope = 0.78;

inline constexpr double volumetricSnowReposeAngleDegrees = 42.0;
inline constexpr double volumetricSnowReposeMinimumUpwardNormal = 0.7431448254773942; // cos(42 deg)
inline constexpr double volumetricSnowSheddingLowerUpwardNormal = 0.64;
inline constexpr double volumetricSnowSheddingUpperUpwardNormal = 0.86;
inline constexpr double volumetricSnowMinimumThicknessMeters = 0.05;
inline constexpr double volumetricSnowMaximumThicknessMeters = 0.85;
inline constexpr double volumetricGlacierSheddingLowerSlope = 0.42;
inline constexpr double volumetricGlacierSheddingUpperSlope = 0.95;
inline constexpr double volumetricGlacialIceMinimumThicknessMeters = 0.35;
inline constexpr double volumetricGlacialIceMaximumThicknessMeters = 2.60;
inline constexpr double volumetricCryosphereWarmCutoffKelvin = 278.5;

// Pass-1 solid seabed depth clamp, abyssal albedo transition, and consolidated sea-ice threshold matching Render
// Pass-2.
inline constexpr double volumetricAbyssalSeabedBlendStartDepthMeters = 40.0;
inline constexpr double volumetricOpaqueSeabedMaximumDepthMeters = 64.0;
inline constexpr double volumetricAbyssalExclusionDepthMeters = 72.0;
inline constexpr glm::vec3 volumetricDeepOceanAbyssalScatterRgb{0.0022f, 0.0105f, 0.0260f};
inline constexpr float volumetricConsolidatedSeaIceThreshold = 0.50f;

[[nodiscard]] inline double clampVolumetricSubmergedBedElevationMeters(double trueBedElevationMeters,
                                                                       double stillWaterReferenceElevationMeters,
                                                                       double liquidWaterElevationMeters) noexcept {
    return surfaceExplorer::clampQuantizedSubmergedBedElevationMeters(
        trueBedElevationMeters, stillWaterReferenceElevationMeters, liquidWaterElevationMeters);
}

[[nodiscard]] inline double clampVolumetricSubmergedBedElevationMeters(
    double trueBedElevationMeters, double stillWaterReferenceElevationMeters) noexcept {
    return clampVolumetricSubmergedBedElevationMeters(trueBedElevationMeters, stillWaterReferenceElevationMeters,
                                                      stillWaterReferenceElevationMeters);
}

// Molten magma-ocean temperature and melt-fraction gates (0.000 m displacement on active magma oceans).
inline constexpr double volumetricMoltenTemperatureLowerKelvin = 880.0;
inline constexpr double volumetricMoltenTemperatureUpperKelvin = 1'040.0;
inline constexpr double volumetricMoltenLiquidLowerFraction = 0.01;
inline constexpr double volumetricMoltenLiquidUpperFraction = 0.05;

// Stratigraphic iron-oxide band pigmentation anchors in linear sRGB (Kokaly et al. 2017; Rye & Holland 1998).
inline constexpr glm::vec3 volumetricIronOxideHematiteBandAlbedoRgb{0.44f, 0.16f, 0.09f};
inline constexpr glm::vec3 volumetricIronReducedSiltBandAlbedoRgb{0.19f, 0.18f, 0.16f};
inline constexpr std::uint64_t volumetricDefaultPlanetSeed = 0x564F4C5445525241ULL;

} // namespace derivean::engine::surfaceVolumetricTerrain
