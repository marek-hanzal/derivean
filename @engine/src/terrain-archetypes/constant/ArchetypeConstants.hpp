#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Raw grey heightmap fallback surface optical defaults (deliberately neutral so uncovered terrain stands out).
inline constexpr glm::vec3 fallbackLinearAlbedoRgb{0.42f, 0.42f, 0.42f};
inline constexpr float fallbackSurfaceRoughness = 0.85f;
inline constexpr double defaultPlanetRadiusMeters = 6'371'000.0;
inline constexpr double defaultSurfaceTemperatureKelvin = 288.15;

// Silicate solidus, liquidus, percolation, and fluid-depth anchors from authoritative simulation EOS.
inline constexpr double silicateSolidusTemperatureKelvin = simulation::planetColumns::basaltSolidusTemperatureKelvin;
inline constexpr double silicateLiquidusTemperatureKelvin = simulation::planetColumns::basaltLiquidusTemperatureKelvin;
inline constexpr double silicateMeltPercolationThreshold = simulation::planetColumns::crustMeltPercolationThreshold;
inline constexpr double minimumMoltenSurfaceTemperatureKelvin =
    simulation::planetColumns::surfaceAccessibleFluidLidTemperatureKelvin;
inline constexpr double moltenTemperatureGateSpanKelvin = 120.0;
inline constexpr double moltenSilicateMinimumLiquidFraction = 0.02;
inline constexpr double moltenSilicateFullLiquidFraction = 0.25;
inline constexpr double moltenMinimumFluidDepthMeters = 0.25;
inline constexpr double moltenMaximumFluidDepthReferenceMeters = 500.0;
inline constexpr double moltenMinimumCrustReferenceMeters = 50.0;

// Dark vesicular silicate reflectance anchors (Pollack, Toon & Khare 1973; Kokaly et al. 2017; docs/credits.md).
inline constexpr glm::vec3 chilledSilicateCrustAlbedoRgb{0.088f, 0.076f, 0.070f};
inline constexpr float chilledSilicateCrustRoughness = 0.76f;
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

// Physical LOD self-gating thresholds for near-field 3D volumetric detail.
inline constexpr std::uint32_t archetypeThreeDimensionalMaximumLodLevel = 2U;
inline constexpr double archetypeThreeDimensionalFadeStartFilterMeters = 1.0;
inline constexpr double archetypeThreeDimensionalCutoffFilterMeters = 2.0;

// Canonical observer-independent horizontal filter width [m] shared across all CPU base-elevation evaluators
// (ground elevation, Jolt fallback collision tiles, far-field aim/teleport, point inspection, and ColumnContextClipmap
// Rings 0..5 covering 0..6.1 km). Finer sub-6 m relief comes exclusively from world-locked 5.88 m Live Meso.
inline constexpr double canonicalSurfaceBaseElevationFilterWidthMeters = 5.0;

// Planet-wide archetype catalog representative pin distribution settings.
inline constexpr std::size_t maximumPinsPerArchetype = 6U;
inline constexpr double primaryPinSeparationDegrees = 45.0;
inline constexpr double secondaryPinSeparationDegrees = 18.0;
inline constexpr double tertiaryPinSeparationDegrees = 8.0;

} // namespace derivean::engine::terrainArchetypes
