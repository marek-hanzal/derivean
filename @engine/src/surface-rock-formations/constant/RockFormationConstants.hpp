#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::surfaceRockFormations {

// Authoritative 3D dual-contoured rock-formation tile dimensions, LOD spacing, deep watertight basal burial, crisp
// cleavage crease threshold, and cache budgets. Geomorphic activation thresholds follow Bruthans et al. (2014, Nature
// Geoscience 7:597-601), Young, Wray and Young (2009, Sandstone Landforms), Ford and Williams (2007, Karst
// Hydrogeology and Geomorphology), Sunamura (1992, Geomorphology of Rocky Coasts), Trenhaile (2015, Earth-Science
// Reviews 150:285-304), Selby (1993, Hillslope Materials and Processes), and Twidale (2002, Granite Landforms).
inline constexpr double rockFormationTileSizeMeters = 16.0;
inline constexpr std::uint32_t rockFormationHorizontalGhostCellMargin = 1U;

inline constexpr double rockFormationLevelOfDetailZeroCellSpacingMeters = 0.5;
inline constexpr std::uint32_t rockFormationLevelOfDetailZeroInteriorCellsPerSide = 32U;
inline constexpr double rockFormationLevelOfDetailZeroMaximumDistanceMeters = 96.0;

inline constexpr double rockFormationLevelOfDetailOneCellSpacingMeters = 1.0;
inline constexpr std::uint32_t rockFormationLevelOfDetailOneInteriorCellsPerSide = 16U;
inline constexpr double rockFormationLevelOfDetailOneMaximumDistanceMeters = 320.0;

inline constexpr double rockFormationLevelOfDetailTwoCellSpacingMeters = 2.0;
inline constexpr std::uint32_t rockFormationLevelOfDetailTwoInteriorCellsPerSide = 8U;
inline constexpr double rockFormationLevelOfDetailTwoMaximumDistanceMeters = 320.0;

inline constexpr double rockFormationBaseBurialMeters = 4.5;
inline constexpr double rockFormationMaximumHeightMeters = 30.0;
inline constexpr double rockFormationVerticalGridMarginMeters = 2.0;
inline constexpr std::uint32_t rockFormationMaximumVerticalCells = 256U;

inline constexpr std::uint32_t rockFormationHermiteBisectionIterations = 3U;
inline constexpr double rockFormationCreaseSplitAngleDegrees = 26.0;
inline constexpr double rockFormationNormalFiniteDifferenceStepMeters = 0.05;

inline constexpr std::size_t rockFormationCacheMaximumResidentTiles = 256U;
inline constexpr std::uint32_t rockFormationMaximumAsynchronousBuildsPerFrame = 6U;
inline constexpr int rockFormationCollisionNeighborhoodReachTiles = 1;

inline constexpr double rockFormationMinimumActiveProvinceWeight = 0.05;
inline constexpr double rockFormationMinimumActiveHeightMeters = 0.05;
inline constexpr double rockFormationMoltenTemperatureCeilingKelvin = 1'100.0;
inline constexpr double rockFormationMoltenLiquidFractionCeiling = 0.05;
inline constexpr double rockFormationAbyssalWaterDepthSkipMeters = 510.0;
inline constexpr double rockFormationCryogenicTemperatureFloorKelvin = 220.0;

// Sandstone rock-city activation ramps (Adrspach / Teplicke skaly / Colorado Plateau; Bruthans et al. 2014;
// Young, Wray and Young 2009).
inline constexpr double sandstoneCoarseThicknessLowerMeters = 35.0;
inline constexpr double sandstoneCoarseThicknessUpperMeters = 120.0;
inline constexpr double sandstoneLithificationLowerFraction = 0.40;
inline constexpr double sandstoneLithificationUpperFraction = 0.75;
inline constexpr double sandstoneShareLowerFraction = 0.35;
inline constexpr double sandstoneShareUpperFraction = 0.65;
inline constexpr double sandstoneBrittleDamageLower = 0.10;
inline constexpr double sandstoneBrittleDamageUpper = 0.35;
inline constexpr double sandstoneShearRateLowerPerSecond = 1.0e-16;
inline constexpr double sandstoneShearRateUpperPerSecond = 8.0e-16;
inline constexpr double sandstoneMacroSlopeLower = 0.015;
inline constexpr double sandstoneMacroSlopeUpper = 0.06;
inline constexpr double sandstoneSubaerialHeightLowerMeters = 2.0;
inline constexpr double sandstoneSubaerialHeightUpperMeters = 8.0;
inline constexpr double sandstoneTemperatureLowerKelvin = 260.0;
inline constexpr double sandstoneTemperatureUpperKelvin = 270.0;
inline constexpr double sandstonePrecipitationLowerMetersPerSecond = 2.0e-9;
inline constexpr double sandstonePrecipitationUpperMetersPerSecond = 1.5e-8;
inline constexpr double sandstoneCanyonExposureLower = 0.20;
inline constexpr double sandstoneCanyonExposureUpper = 0.55;
inline constexpr double sandstoneBedrockExposureLower = 0.25;
inline constexpr double sandstoneBedrockExposureUpper = 0.65;
inline constexpr double sandstoneMinimumPillarHeightMeters = 12.0;
inline constexpr double sandstoneMaximumPillarHeightMeters = 26.0;

// Humid karst crag-buttress and natural-arch activation ramps (Guilin / Tsingy / Ha Long; Ford and Williams 2007).
inline constexpr double karstCarbonateThicknessLowerMeters = 45.0;
inline constexpr double karstCarbonateThicknessUpperMeters = 160.0;
inline constexpr double karstLithificationLowerFraction = 0.35;
inline constexpr double karstLithificationUpperFraction = 0.70;
inline constexpr double karstCarbonateShareLowerFraction = 0.45;
inline constexpr double karstCarbonateShareUpperFraction = 0.75;
inline constexpr double karstAridityLowerIndex = 1.1;
inline constexpr double karstAridityUpperIndex = 2.0;
inline constexpr double karstPrecipitationLowerMetersPerSecond = 6.0e-9;
inline constexpr double karstPrecipitationUpperMetersPerSecond = 2.5e-8;
inline constexpr double karstTemperatureLowerKelvin = 273.0;
inline constexpr double karstTemperatureUpperKelvin = 285.0;
inline constexpr double karstMacroSlopeLower = 0.012;
inline constexpr double karstMacroSlopeUpper = 0.035;
inline constexpr double karstCanyonExposureLower = 0.15;
inline constexpr double karstCanyonExposureUpper = 0.50;
inline constexpr double karstBedrockExposureLower = 0.20;
inline constexpr double karstBedrockExposureUpper = 0.55;
inline constexpr double karstMinimumTowerHeightMeters = 12.0;
inline constexpr double karstMaximumTowerHeightMeters = 24.0;

// Wave-cut sea-cliff notch and sea-arch activation ramps (Etretat / Twelve Apostles; Sunamura 1992; Trenhaile 2015).
inline constexpr double seaCliffExposureLowerWeight = 0.35;
inline constexpr double seaCliffExposureUpperWeight = 0.75;
inline constexpr double seaCliffTemperatureLowerKelvin = 265.0;
inline constexpr double seaCliffTemperatureUpperKelvin = 274.0;
inline constexpr double seaCliffLittoralLowerStartMeters = -2.5;
inline constexpr double seaCliffLittoralLowerEndMeters = 0.0;
inline constexpr double seaCliffLittoralUpperStartMeters = 8.5;
inline constexpr double seaCliffLittoralUpperEndMeters = 12.0;
inline constexpr double seaCliffMinimumHeightMeters = 10.0;
inline constexpr double seaCliffMaximumHeightMeters = 22.0;

// Universal steep/rocky structural regimes: alpine crystalline crags, stratified canyon/volcanic/fault escarpment
// ledges, and grounded rocky hillslope outcrops/tors (Selby 1993; Twidale 2002).
inline constexpr double terrestrialSubaerialHeightLowerMeters = 1.0;
inline constexpr double terrestrialSubaerialHeightUpperMeters = 5.0;

inline constexpr double alpineCragSlopeLower = 0.42;
inline constexpr double alpineCragSlopeUpper = 0.78;
inline constexpr double alpineCragCirqueLowerWeight = 0.18;
inline constexpr double alpineCragCirqueUpperWeight = 0.55;
inline constexpr double alpineCragBedrockExposureLower = 0.50;
inline constexpr double alpineCragBedrockExposureUpper = 0.85;
inline constexpr double alpineCragMinimumHeightMeters = 4.5;
inline constexpr double alpineCragMaximumHeightMeters = 16.0;

inline constexpr double escarpmentCanyonExposureLower = 0.16;
inline constexpr double escarpmentCanyonExposureUpper = 0.52;
inline constexpr double escarpmentCalderaLowerWeight = 0.18;
inline constexpr double escarpmentCalderaUpperWeight = 0.55;
inline constexpr double escarpmentBrecciaLowerWeight = 0.22;
inline constexpr double escarpmentBrecciaUpperWeight = 0.58;
inline constexpr double escarpmentBrecciaSlopeLower = 0.18;
inline constexpr double escarpmentBrecciaSlopeUpper = 0.48;
inline constexpr double escarpmentMinimumHeightMeters = 4.0;
inline constexpr double escarpmentMaximumHeightMeters = 14.0;

inline constexpr double bedrockOutcropExposureLower = 0.35;
inline constexpr double bedrockOutcropExposureUpper = 0.72;
inline constexpr double bedrockOutcropSoilLowerMeters = 0.25;
inline constexpr double bedrockOutcropSoilUpperMeters = 0.45;
inline constexpr double bedrockOutcropMinimumHeightMeters = 1.5;
inline constexpr double bedrockOutcropMaximumHeightMeters = 6.0;

// Analytical overhang, crevice, and basal contact ambient occlusion parameters.
inline constexpr std::array<double, 3U> rockFormationOcclusionTapDistancesMeters{1.2, 3.2, 6.8};
inline constexpr std::array<double, 3U> rockFormationOcclusionTapWeights{0.45, 0.35, 0.20};
inline constexpr double rockFormationCreviceTapDistanceMeters = 0.65;
inline constexpr double rockFormationBasalContactHeightMeters = 1.2;
inline constexpr double rockFormationBasalContactMaximumOcclusion = 0.58;

} // namespace derivean::engine::surfaceRockFormations
