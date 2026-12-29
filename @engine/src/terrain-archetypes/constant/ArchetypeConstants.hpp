#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Raw grey heightmap fallback surface optical defaults (deliberately neutral so uncovered terrain stands out).
inline constexpr glm::vec3 fallbackLinearAlbedoRgb{0.42f, 0.42f, 0.42f};
inline constexpr float fallbackSurfaceRoughness = 0.85f;
inline constexpr double defaultPlanetRadiusMeters = 6'371'000.0;
inline constexpr double defaultSurfaceTemperatureKelvin = 288.15;

// Silicate solidus, liquidus, percolation, and cooling-crust thermal anchors from authoritative simulation EOS.
inline constexpr double silicateSolidusTemperatureKelvin = simulation::planetColumns::basaltSolidusTemperatureKelvin;
inline constexpr double silicateLiquidusTemperatureKelvin = simulation::planetColumns::basaltLiquidusTemperatureKelvin;
inline constexpr double silicateMeltPercolationThreshold = simulation::planetColumns::crustMeltPercolationThreshold;
inline constexpr double minimumMoltenSurfaceTemperatureKelvin =
    simulation::planetColumns::surfaceAccessibleFluidLidTemperatureKelvin;
inline constexpr double moltenTemperatureGateSpanKelvin = 120.0;
inline constexpr double moltenSilicateMinimumLiquidFraction = 0.02;
inline constexpr double moltenSilicateFullLiquidFraction = 0.25;
inline constexpr double moltenCrustSuperheatedMeltoutStartKelvin =
    surfaceExplorer::magmaCrustSuperheatedMeltoutStartKelvin;
inline constexpr double moltenCrustSuperheatedMeltoutCompleteKelvin =
    surfaceExplorer::magmaCrustSuperheatedMeltoutCompleteKelvin;
inline constexpr double moltenMinimumFluidDepthMeters = 0.25;
inline constexpr double moltenMaximumFluidDepthReferenceMeters = 500.0;
inline constexpr double moltenMinimumCrustReferenceMeters = 50.0;
inline constexpr double moltenCrustLargeShieldScaleMeters = 63.0;
inline constexpr double moltenCrustRaftPlateScaleMeters = 28.0;
inline constexpr double moltenCrustSubFractureScaleMeters = 10.5;
inline constexpr double moltenCrustMacroConvectionScaleMeters = 336.0;
inline constexpr double moltenCrustMesoConvectionScaleMeters = 168.0;
inline constexpr double moltenCrustMegaConvectionScaleMeters = 672.0;
inline constexpr double moltenCrustDomainWarpScaleMeters = 14.0;
inline constexpr double moltenCrustSurfaceRoughnessScaleMeters = 5.25;
inline constexpr double moltenCrustLargeShieldWarpAmplitudeMeters = 5.40;
inline constexpr double moltenCrustDomainWarpAmplitudeMeters = 1.85;
inline constexpr double moltenCrustSubFractureWarpAmplitudeMeters = 0.55;
inline constexpr double moltenCrustShieldElevationAmplitudeMeters = 1.90;
inline constexpr double moltenCrustRaftElevationAmplitudeMeters = 1.45;
inline constexpr double moltenCrustFounderElevationAmplitudeMeters = 0.72;
inline constexpr double moltenCrustRimUpCurlElevationMeters = 0.48;
inline constexpr double moltenCrustCompressionRidgeBoostMeters = 0.78;
inline constexpr double moltenCrustTopRoughnessAmplitudeMeters = 0.36;
inline constexpr double moltenCrustPerSlabBuoyancyAmplitudeMeters = 0.46;
inline constexpr double moltenCrustMaximumTiltRiseMeters = 1.55;
inline constexpr double moltenCrustMaximumTiltDropMeters = 1.65;
inline constexpr double moltenCrustFractureRecessMeters = 0.90;
inline constexpr double moltenCrustUpwellingPoolRecessMeters = 1.35;
inline constexpr double moltenCrustSolidifiedSeamRecessMeters = 0.22;
inline constexpr double moltenCrustSlabWallWidthMeters = 0.58;
inline constexpr double moltenCrustSecondarySlabWallWidthMeters = 0.40;
inline constexpr double moltenCrustPrimaryRiftMaximumHalfWidthMeters = 1.15;
inline constexpr double moltenCrustSecondaryRiftWidthRatio = 0.26;
inline constexpr double moltenCrustCompressionRiftScale = 0.58;
inline constexpr double moltenCrustUpwellingPoolErosionMeters = 7.8;
inline constexpr double moltenCrustSubductionOverflowStartMeters = 0.24;
inline constexpr double moltenCrustSubductionOverflowFullMeters = -0.82;
inline constexpr double moltenCrustReliefFilterFadeStartMeters = 4.0;
inline constexpr double moltenCrustReliefFilterFadeEndMeters = 24.0;
inline constexpr double moltenCrustOldSlabTemperatureRatio = 0.42;
inline constexpr double moltenCrustOldSlabMinimumKelvin = 560.0;
inline constexpr double moltenCrustOldSlabMaximumKelvin = 1'200.0;
inline constexpr double moltenCrustMidSlabTemperatureRatio = 0.52;
inline constexpr double moltenCrustMidSlabMinimumKelvin = 700.0;
inline constexpr double moltenCrustMidSlabMaximumKelvin = 1'420.0;
inline constexpr double moltenCrustYoungSlabTemperatureRatio = 0.64;
inline constexpr double moltenCrustYoungSlabMinimumKelvin = 860.0;
inline constexpr double moltenCrustYoungSlabMaximumKelvin = 1'680.0;
inline constexpr double moltenCrustRimLowerLipTemperatureRatio = 0.84;
inline constexpr double moltenCrustRimLowerLipMinimumKelvin = 1'250.0;
inline constexpr double moltenCrustRimLowerLipMaximumKelvin = 2'080.0;
inline constexpr double moltenCrustRimMidWallTemperatureRatio = 0.72;
inline constexpr double moltenCrustRimMidWallMinimumKelvin = 1'020.0;
inline constexpr double moltenCrustRimMidWallMaximumKelvin = 1'820.0;
inline constexpr double moltenCrustSlabCenterCoolingScale = 0.94;
inline constexpr double moltenCrustSlabMarginConductionReachMeters = 3.5;
inline constexpr double moltenCrustMinimumChilledSkinKelvin = moltenCrustOldSlabMinimumKelvin;

// Dark charcoal vesicular crust slabs and dark glassy molten silicate reflectance anchors
// (Pollack, Toon & Khare 1973; Kokaly et al. 2017; docs/credits.md). Visible incandescence is purely Planck emission.
inline constexpr glm::vec3 chilledSilicateCrustAlbedoRgb{0.088f, 0.076f, 0.070f};
inline constexpr float chilledSilicateCrustRoughness = 0.76f;
inline constexpr glm::vec3 incandescentFractureLinearAlbedoRgb{0.055f, 0.042f, 0.036f};
inline constexpr float moltenFractureSurfaceRoughness = 0.28f;
inline constexpr glm::vec3 moltenSilicateOpticalAbsorptionRgb{12.0f, 18.0f, 28.0f};

// Column-local liquid water ocean classification and seabed/fluid optical anchors (zero global sea level).
inline constexpr double liquidWaterMinimumDepthMeters = 0.05;
inline constexpr double liquidWaterFullDepthMeters = 0.50;
inline constexpr double liquidWaterSupercriticalCutoffKelvin =
    simulation::planetColumns::planetaryHydrationSupercriticalUpperTemperatureKelvin;
inline constexpr double liquidWaterSupercriticalTransitionSpanKelvin =
    simulation::planetColumns::planetaryHydrationSupercriticalTransitionWidthKelvin;
inline constexpr double seabedMicroReliefAmplitudeMeters = 0.12;
inline constexpr double seabedMicroReliefScaleMeters = 12.0;
inline constexpr double seabedMicroReliefFadeDepthMeters = 60.0;

// Pure liquid water spectral absorption [m^-1] (Pope & Fry 1997, Applied Optics 36(33):8710-8723; docs/credits.md).
inline constexpr glm::vec3 pureLiquidWaterOpticalAbsorptionRgb{0.340f, 0.0434f, 0.00635f};

// Data-driven solid seabed linear albedo anchors (Kokaly et al. 2017 USGS Spectral Library v7; docs/credits.md).
inline constexpr glm::vec3 maficCrustLinearAlbedoRgb = surfaceExplorer::freshMaficBasaltAlbedoRgb;
inline constexpr glm::vec3 felsicCrustLinearAlbedoRgb = surfaceExplorer::coolFelsicGraniteAlbedoRgb;
inline constexpr glm::vec3 carbonateCrustLinearAlbedoRgb = surfaceExplorer::paleLimestoneChalkAlbedoRgb;
inline constexpr glm::vec3 biogenicCarbonateSeabedLinearAlbedoRgb = surfaceExplorer::biogenicReefCoralSandAlbedoRgb;
inline constexpr float submergedSeabedRoughness = 0.42f;
inline constexpr float defaultSolidCrustRoughness = 0.82f;

// Orthogonal dynamic live surficial state constants (snow/ice 3D cap, rainfall wetness, deposited material).
inline constexpr double snowPackBulkDensityKilogramsPerCubicMeter = 320.0;
inline constexpr double snowCapFullOpticalThicknessMeters = 0.35;
inline constexpr double maximumSnowCapThicknessMeters = 4.0;
inline constexpr double terrestrialIceCapThicknessScaleMeters = 0.70;
inline constexpr double snowCapGlacialCompactionStartMeters = 1.2;
inline constexpr double snowCapGlacialCompactionFullMeters = 3.0;
inline constexpr double snowCapSheddingSlopeLowerGradient = surfaceExplorer::snowSheddingSlopeLowerGradient;
inline constexpr double snowCapSheddingSlopeUpperGradient = surfaceExplorer::snowSheddingSlopeUpperGradient;
inline constexpr double snowFreezingFullTemperatureKelvin =
    simulation::columnHydrosphere::cryosphereSnowfallTransitionLowerKelvin;
inline constexpr double snowFreezingUpperTemperatureKelvin =
    simulation::columnHydrosphere::cryosphereSnowfallTransitionUpperKelvin;
inline constexpr glm::vec3 snowCapLinearAlbedoRgb = surfaceExplorer::alpineFineSnowpackAlbedoRgb;
inline constexpr float snowCapSurfaceRoughness = surfaceExplorer::alpineFineSnowpackRoughness;
inline constexpr glm::vec3 glacialIceCapLinearAlbedoRgb = surfaceExplorer::compactedGlacialBlueIceAlbedoRgb;
inline constexpr float glacialIceCapSurfaceRoughness = surfaceExplorer::compactedGlacialBlueIceRoughness;

inline constexpr double livePrecipitationFullWetnessRateMetersPerSecond = 2.5e-6;
inline constexpr double wetnessFreezingFloorTemperatureKelvin =
    simulation::columnHydrosphere::cryosphereSnowfallTransitionLowerKelvin;
inline constexpr float wetSurfaceMinimumRoughness = 0.18f;
inline constexpr float wetSurfaceRoughnessReduction = 0.45f;
inline constexpr double depositedMaterialFullBlendThicknessMeters = 0.15;
inline constexpr double referencePoreFluidSaturationMassPerSquareMeter = 250.0;
inline constexpr double exposedCarbonateDominanceThicknessMeters = 4.0;

// Deterministic micro-clutter channel limits, physical LOD self-gating thresholds, and category codes.
inline constexpr std::uint32_t archetypeThreeDimensionalMaximumLodLevel = 2U;
inline constexpr double archetypeThreeDimensionalFadeStartFilterMeters = 1.0;
inline constexpr double archetypeThreeDimensionalCutoffFilterMeters = 2.0;

inline constexpr std::uint32_t microClutterMaximumLodLevel = 1U;
inline constexpr double microClutterClastFadeStartDistanceMeters = 90.0;
inline constexpr double microClutterClastCutoffDistanceMeters = 150.0;
inline constexpr double microClutterVegetationFadeStartDistanceMeters = 50.0;
inline constexpr double microClutterVegetationCutoffDistanceMeters = 80.0;
inline constexpr double microClutterFadeStartDistanceMeters = microClutterClastFadeStartDistanceMeters;
inline constexpr double microClutterCutoffDistanceMeters = microClutterClastCutoffDistanceMeters;
inline constexpr double microClutterFadeStartMetersPerPixel = 0.14;
inline constexpr double microClutterCutoffMetersPerPixel = 0.25;
inline constexpr double microClutterVegetationFadeStartMetersPerPixel = 0.09;
inline constexpr double microClutterVegetationCutoffMetersPerPixel = 0.16;

inline constexpr std::size_t maximumClastInstancesPerArchetypeSample = 24U;
inline constexpr std::size_t maximumVegetationInstancesPerArchetypeSample = 36U;
inline constexpr std::size_t maximumInstancesPerArchetypeSample =
    maximumClastInstancesPerArchetypeSample + maximumVegetationInstancesPerArchetypeSample;
inline constexpr std::size_t maximumClastInstancesPerMicroClutterTile = 320U;
inline constexpr std::size_t maximumVegetationInstancesPerMicroClutterTile = 640U;
inline constexpr double microClutterPatchHalfExtentMeters = 6.0;
inline constexpr double microClutterClastLatticeSpacingMeters = 8.0;
inline constexpr double microClutterClastClusterHaloMeters = 6.2;
inline constexpr double microClutterVegetationLatticeSpacingMeters = 4.6;
inline constexpr double microClutterVegetationClusterHaloMeters = 2.6;
inline constexpr double microClutterMinimumScaleMeters = 0.18;
inline constexpr double microClutterMaximumScaleMeters = 0.92;
inline constexpr double angularTalusBlockMinimumScaleMeters = 0.18;
inline constexpr double angularTalusBlockMaximumScaleMeters = 2.20;
inline constexpr double roundedRiverBoulderMinimumScaleMeters = 0.18;
inline constexpr double roundedRiverBoulderMaximumScaleMeters = 1.55;
inline constexpr double groundVegetationTuftMinimumScaleMeters = 0.18;
inline constexpr double groundVegetationTuftMaximumScaleMeters = 0.65;
inline constexpr double groundVegetationMinimumTemperatureKelvin = 275.0;
inline constexpr double groundVegetationMaximumTemperatureKelvin = 318.0;
inline constexpr double groundVegetationMaximumWaterDepthMeters = 0.05;
inline constexpr double shallowShorelineClastStartDepthMeters = 4.0;
inline constexpr double shallowShorelineClastCutoffDepthMeters = 45.0;
inline constexpr std::uint16_t microClutterCategoryChilledCrustBlock = 1U;
inline constexpr std::uint16_t microClutterCategoryShorelineClast = 2U;
inline constexpr std::uint16_t microClutterCategoryCarbonateRubble = 3U;
inline constexpr std::uint16_t microClutterCategoryAngularTalusBlock = 4U;
inline constexpr std::uint16_t microClutterCategoryRoundedRiverBoulder = 5U;
inline constexpr std::uint16_t microClutterCategoryGroundVegetationTuft = 6U;

// Planet-wide archetype catalog representative pin distribution settings.
inline constexpr std::size_t maximumPinsPerArchetype = 6U;
inline constexpr double primaryPinSeparationDegrees = 45.0;
inline constexpr double secondaryPinSeparationDegrees = 18.0;
inline constexpr double tertiaryPinSeparationDegrees = 8.0;

} // namespace derivean::engine::terrainArchetypes
