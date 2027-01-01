#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Categorical surface layer regime codes carried by SurfaceMaterialLayerStack for shader-side material separation.
inline constexpr std::uint8_t surfaceLithologyFamilyGraniteFelsic = 0U;
inline constexpr std::uint8_t surfaceLithologyFamilySandstoneSedimentary = 1U;
inline constexpr std::uint8_t surfaceLithologyFamilyBasaltMafic = 2U;
inline constexpr std::uint8_t surfaceLithologyFamilyLimestoneCarbonate = 3U;
inline constexpr std::uint8_t surfaceLithologyFamilyShaleFine = 4U;
inline constexpr std::uint8_t surfaceLithologyFamilyEvaporite = 5U;

inline constexpr std::uint8_t surfaceSoilRegimeNone = 0U;
inline constexpr std::uint8_t surfaceSoilRegimeDarkHumusLoam = 1U;
inline constexpr std::uint8_t surfaceSoilRegimeOchreAridClayLaterite = 2U;
inline constexpr std::uint8_t surfaceSoilRegimeGlacialRockFlour = 3U;
inline constexpr std::uint8_t surfaceSoilRegimeAeolianBeachSand = 4U;
inline constexpr std::uint8_t surfaceSoilRegimeWetRiparianSilt = 5U;
inline constexpr std::uint8_t surfaceSoilRegimeIronDeflationRegolith = 6U;

inline constexpr std::uint8_t surfaceVegetationRegimeNone = 0U;
inline constexpr std::uint8_t surfaceVegetationRegimeTundraMossLichen = 1U;
inline constexpr std::uint8_t surfaceVegetationRegimeHumidMeadowGrass = 2U;
inline constexpr std::uint8_t surfaceVegetationRegimeDrySteppeGrass = 3U;
inline constexpr std::uint8_t surfaceVegetationRegimeTemperateWoodlandFloor = 4U;
inline constexpr std::uint8_t surfaceVegetationRegimeBorealConiferFloor = 5U;

// Measured USGS Spectral Library Version 7 (Kokaly et al. 2017, USGS Data Series 1035; docs/credits.md) linear sRGB
// visible diffuse albedos and dielectric roughness / grain-scale anchors for continuous planetary surface materials.
inline constexpr glm::vec3 freshMaficBasaltAlbedoRgb{0.058f, 0.056f, 0.055f};
inline constexpr float freshMaficBasaltRoughness = 0.78f;
inline constexpr float freshMaficBasaltGrainScale = 0.67f;

inline constexpr glm::vec3 weatheredMaficRegolithAlbedoRgb{0.135f, 0.105f, 0.088f};
inline constexpr float weatheredMaficRegolithRoughness = 0.86f;
inline constexpr float weatheredMaficRegolithGrainScale = 0.50f;

inline constexpr glm::vec3 coolFelsicGraniteAlbedoRgb{0.24f, 0.255f, 0.275f};
inline constexpr glm::vec3 darkFracturedGneissAlbedoRgb{0.13f, 0.14f, 0.155f};
inline constexpr glm::vec3 warmFeldsparGraniteAlbedoRgb{0.30f, 0.285f, 0.275f};
inline constexpr float felsicGraniteRoughness = 0.70f;
inline constexpr float felsicGraniteGrainScale = 0.38f;

inline constexpr glm::vec3 aridSandstoneOchreAlbedoRgb{0.42f, 0.23f, 0.14f};
inline constexpr glm::vec3 aridLimestoneBuffStrataAlbedoRgb{0.46f, 0.39f, 0.29f};
inline constexpr float aridSandstoneOchreRoughness = 0.86f;
inline constexpr float aridSandstoneOchreGrainScale = 0.25f;

// Additional USGS Spectral Library v7 (Kokaly et al. 2017) rock-cycle sedimentary, volcanic, and alpine anchors, plus
// pre-GOE anoxic drab gray-olive sandstone & regolith anchors (Rye & Holland 1998, Am. J. Sci. 298; docs/credits.md).
inline constexpr glm::vec3 anoxicDrabSandstoneAlbedoRgb{0.31f, 0.315f, 0.28f};
inline constexpr glm::vec3 anoxicAridLateriteDrabAlbedoRgb{0.27f, 0.275f, 0.25f};
inline constexpr double redbedOxygenationLowerPascals = 50.0;
inline constexpr double redbedOxygenationUpperPascals = 2'000.0;
inline constexpr glm::vec3 redbedSandstoneAlbedoRgb{0.48f, 0.20f, 0.11f};
inline constexpr glm::vec3 ironOxideHematiteBandAlbedoRgb{0.34f, 0.11f, 0.06f};
inline constexpr glm::vec3 buffQuartzSandstoneAlbedoRgb{0.54f, 0.45f, 0.31f};
inline constexpr glm::vec3 aridVariegatedShaleAlbedoRgb{0.31f, 0.22f, 0.19f};
inline constexpr glm::vec3 humidDarkShaleAlbedoRgb{0.14f, 0.145f, 0.15f};
inline constexpr float sedimentaryShaleRoughness = 0.84f;
inline constexpr float sedimentaryShaleGrainScale = 0.20f;
inline constexpr glm::vec3 paleLimestoneChalkAlbedoRgb{0.62f, 0.60f, 0.54f};
inline constexpr glm::vec3 weatheredKarstLimestoneAlbedoRgb{0.44f, 0.45f, 0.46f};
// Biogenic aragonite coral-sand reef seabed (Kleypas et al. 1999; feeds Pope & Fry 1997 turquoise lagoons) and
// uplifted fossiliferous reef limestone/chalk outcrops (Kokaly et al. 2017 USGS Spectral Library v7 calcite/aragonite).
inline constexpr glm::vec3 biogenicReefCoralSandAlbedoRgb{0.68f, 0.65f, 0.56f};
inline constexpr float biogenicReefCoralSandRoughness = 0.84f;
inline constexpr float biogenicReefCoralSandGrainScale = 0.22f;
inline constexpr glm::vec3 fossilReefLimestoneAlbedoRgb{0.66f, 0.63f, 0.56f};
inline constexpr double submergedReefOpticsFullDepthMeters = 25.0;
inline constexpr double submergedReefOpticsCutoffDepthMeters = 65.0;
inline constexpr float limestoneBedrockRoughness = 0.78f;
inline constexpr float limestoneBedrockGrainScale = 0.28f;
inline constexpr glm::vec3 evaporiteSaltPolygonAlbedoRgb{0.76f, 0.74f, 0.70f};
inline constexpr float evaporiteSaltPolygonMinimumRoughness = 0.42f;
inline constexpr float evaporiteSaltPolygonMaximumRoughness = 0.58f;
inline constexpr glm::vec3 alpineLeucograniteAlbedoRgb{0.34f, 0.35f, 0.37f};
inline constexpr glm::vec3 glacialMoraineFlourAlbedoRgb{0.30f, 0.31f, 0.32f};
inline constexpr float glacialMoraineRoughness = 0.85f;
inline constexpr float glacialMoraineGrainScale = 0.58f;
inline constexpr glm::vec3 oxidizedBasaltScoriaAlbedoRgb{0.18f, 0.09f, 0.07f};
inline constexpr glm::vec3 andesiticTuffAlbedoRgb{0.28f, 0.27f, 0.26f};
inline constexpr float volcanicScoriaRoughness = 0.90f;
inline constexpr float volcanicScoriaGrainScale = 0.72f;

inline constexpr float seaCliffSaltSprayAlbedoMultiplier = 0.90f;
inline constexpr float shorePlatformWetSplashAlbedoMultiplier = 0.72f;

inline constexpr glm::vec3 quartzArkosicSandAlbedoRgb{0.54f, 0.44f, 0.30f};
inline constexpr float quartzArkosicSandRoughness = 0.88f;
inline constexpr float quartzArkosicSandGrainScale = 0.08f;

inline constexpr glm::vec3 maficVolcanicBlackSandAlbedoRgb{0.075f, 0.073f, 0.072f};
inline constexpr float maficVolcanicBlackSandRoughness = 0.84f;
inline constexpr float maficVolcanicBlackSandGrainScale = 0.10f;

inline constexpr glm::vec3 humidAlluvialLoamAlbedoRgb{0.175f, 0.148f, 0.115f};
inline constexpr float humidAlluvialLoamRoughness = 0.74f;
inline constexpr float humidAlluvialLoamGrainScale = 0.22f;

// Continuous pedogenic organic loam and matte terrestrial foliage groundcover linear sRGB anchors (Kokaly et al. 2017;
// Bonan 2008; Betts 2000; docs/credits.md). Strictly matte dielectric roughness (~0.90-0.92, zero plastic specular).
inline constexpr glm::vec3 organicHumusSoilAlbedoRgb{0.088f, 0.068f, 0.048f};
inline constexpr float organicHumusSoilRoughness = 0.90f;
inline constexpr float organicHumusSoilGrainScale = 0.30f;

inline constexpr glm::vec3 tundraMossLichenAlbedoRgb{0.135f, 0.145f, 0.092f};
inline constexpr glm::vec3 humidMeadowGrassAlbedoRgb{0.082f, 0.148f, 0.046f};
inline constexpr glm::vec3 semiAridSteppeGrassAlbedoRgb{0.210f, 0.175f, 0.082f};
inline constexpr glm::vec3 borealConiferCanopyAlbedoRgb{0.032f, 0.062f, 0.042f};
inline constexpr glm::vec3 temperateWoodlandCanopyAlbedoRgb{0.040f, 0.088f, 0.032f};
inline constexpr float vegetationGroundcoverRoughness = 0.92f;
inline constexpr float vegetationGroundcoverGrainScale = 0.36f;
inline constexpr double vegetationCliffSuppressionSlopeLowerGradient = 0.49; // ~26 deg
inline constexpr double vegetationCliffSuppressionSlopeUpperGradient = 0.70; // ~35 deg

inline constexpr glm::vec3 aridEvaporitePlayaAlbedoRgb{0.68f, 0.655f, 0.615f};
inline constexpr float aridEvaporitePlayaGrainScale = 0.05f;

inline constexpr glm::vec3 deflationIronLagAlbedoRgb{0.135f, 0.108f, 0.092f};
inline constexpr float deflationIronLagRoughness = 0.72f;
inline constexpr float deflationIronLagGrainScale = 0.90f;

inline constexpr glm::vec3 metallicIronCrustAlbedoRgb{0.072f, 0.076f, 0.086f};

// Fine alpine/polar snowpack (Wiscombe & Warren 1980) and compacted glacial blue ice (Warren 1982; docs/credits.md).
inline constexpr glm::vec3 alpineFineSnowpackAlbedoRgb{0.82f, 0.85f, 0.90f};
inline constexpr float alpineFineSnowpackRoughness = 0.52f;
inline constexpr float alpineFineSnowpackGrainScale = 0.05f;

inline constexpr glm::vec3 compactedGlacialBlueIceAlbedoRgb{0.34f, 0.55f, 0.69f};
inline constexpr float compactedGlacialBlueIceRoughness = 0.30f;
inline constexpr float compactedGlacialBlueIceGrainScale = 0.08f;

// Continuous physical phase, slope, coastal, riparian, and cryosphere gating thresholds.
inline constexpr double geologicalOpticsHotGuardLowerKelvin = 820.0;
inline constexpr double geologicalOpticsHotGuardUpperKelvin = 900.0;
inline constexpr double geologicalOpticsLiquidGuardLowerFraction = 0.01;
inline constexpr double geologicalOpticsLiquidGuardUpperFraction = 0.05;

inline constexpr double bedrockExposureSlopeLowerGradient = 0.22;
inline constexpr double bedrockExposureSlopeUpperGradient = 0.72;
inline constexpr double tectonicConvergenceExposureScalePerSecond = 2.0e-15;

inline constexpr double coastalBeachSandUpperHeightMeters = 8.0;
inline constexpr double shallowShelfSandMaximumDepthMeters = 30.0;
inline constexpr double deepSubmergedNoiseSkipDepthMeters = 45.0;

inline constexpr double riparianReferenceRunoffDischargeCubicMetersPerSecond = 250.0;
inline constexpr double riparianMaximumGroundWetness = 0.40;
inline constexpr double riparianDampSoilRoughness = 0.82;

inline constexpr double snowSheddingSlopeLowerGradient = 0.67; // ~34 deg avalanche shedding onset
inline constexpr double snowSheddingSlopeUpperGradient = 1.19; // ~50 deg bare alpine rock face
inline constexpr double alpineCrestScourSlopeLowerGradient = 0.46;
inline constexpr double alpineCrestScourSlopeUpperGradient = 0.88;
inline constexpr double alpineConvexRidgeLaplacianLowerPerMeter = 4.0e-9;
inline constexpr double alpineConvexRidgeLaplacianUpperPerMeter = 2.5e-8;
inline constexpr double snowAltitudeCoolingLowerKelvin = 267.0;
inline constexpr double snowAltitudeCoolingUpperKelvin = 275.5;
inline constexpr double snowPrecipitationSupplyLowerMetersPerSecond = 1.0e-9;
inline constexpr double snowPrecipitationSupplyUpperMetersPerSecond = 1.2e-8;

// Tropospheric moist/dry environmental lapse multipliers relative to dry adiabatic g / c_p and ISO 2533:1975
// International Standard Atmosphere baseline tropospheric lapse rate (0.0065 K/m; docs/credits.md).
inline constexpr double moistEnvironmentalLapseDryAdiabaticRatio = 0.65;
inline constexpr double dryEnvironmentalLapseDryAdiabaticRatio = 0.75;
inline constexpr double environmentalLapseThinAtmospherePressureScalePascals = 200.0;
inline constexpr double maximumEnvironmentalLapseRateKelvinPerMeter = 0.05;
inline constexpr double standardTroposphericEnvironmentalLapseRateKelvinPerMeter = 0.0065;

[[nodiscard]] inline double resolveSurfaceEnvironmentalLapseRateKelvinPerMeter(
    bool hasAtmosphere, double explicitEnvironmentalLapseRateKelvinPerMeter,
    double atmosphericPressureScale = 1.0) noexcept {
    if (!hasAtmosphere || !std::isfinite(atmosphericPressureScale) || !(atmosphericPressureScale > 0.0)) {
        return 0.0;
    }
    if (std::isfinite(explicitEnvironmentalLapseRateKelvinPerMeter) &&
        explicitEnvironmentalLapseRateKelvinPerMeter > 0.0) {
        return std::clamp(explicitEnvironmentalLapseRateKelvinPerMeter, 0.0,
                          maximumEnvironmentalLapseRateKelvinPerMeter);
    }
    return standardTroposphericEnvironmentalLapseRateKelvinPerMeter;
}

} // namespace derivean::engine::surfaceExplorer
