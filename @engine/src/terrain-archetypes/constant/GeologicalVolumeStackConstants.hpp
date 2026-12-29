#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

inline constexpr std::size_t maximumPreparedGeologicalHorizons =
    static_cast<std::size_t>(simulation::columnStratigraphy::maximumStratigraphicUnitsPerColumn);

// Surficial 3D deposit regime identifiers carried by GeologicalFieldSample (Pass 5).
inline constexpr std::uint8_t surficialDepositKindNone = 0U;
inline constexpr std::uint8_t surficialDepositKindTalus = 1U;
inline constexpr std::uint8_t surficialDepositKindSoilMantle = 2U;
inline constexpr std::uint8_t surficialDepositKindSnowMantle = 3U;
inline constexpr std::uint8_t surficialDepositKindGlacialIce = 4U;

// Uniform data-driven constituent mechanical and optical property row evaluated across all conserved crustal
// constituents (Selby 1993; Paterson & Wong 2005; Kokaly et al. 2017 USGS Spectral Library v7; docs/credits.md).
struct GeologicalConstituentPropertyRow {
    double grainDensityKilogramsPerCubicMeter = 2'700.0;
    float intrinsicHardness = 0.50f;
    float intrinsicBrittleness = 0.50f;
    glm::vec3 linearAlbedoRgb{0.35f, 0.35f, 0.35f};
    float roughness = 0.80f;
    std::uint8_t volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
};

inline constexpr std::size_t geologicalConstituentIndexCrystallineMafic = 0U;
inline constexpr std::size_t geologicalConstituentIndexCrystallineFelsic = 1U;
inline constexpr std::size_t geologicalConstituentIndexCoarseClastic = 2U;
inline constexpr std::size_t geologicalConstituentIndexFineClastic = 3U;
inline constexpr std::size_t geologicalConstituentIndexCarbonate = 4U;
inline constexpr std::size_t geologicalConstituentIndexEvaporite = 5U;
inline constexpr std::size_t geologicalConstituentIndexSurfaceIron = 6U;
inline constexpr std::size_t geologicalConstituentCount = 7U;

inline constexpr std::array<GeologicalConstituentPropertyRow, geologicalConstituentCount>
    geologicalConstituentPropertyTable{{
        // 0: Crystalline mafic silicate (basaltic / gabbroic lithology).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.84f,
            .intrinsicBrittleness = 0.78f,
            .linearAlbedoRgb = surfaceExplorer::freshMaficBasaltAlbedoRgb,
            .roughness = surfaceExplorer::freshMaficBasaltRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterMaficCrystalline,
        },
        // 1: Crystalline felsic silicate (granitoid / metamorphic basement).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.88f,
            .intrinsicBrittleness = 0.82f,
            .linearAlbedoRgb = surfaceExplorer::coolFelsicGraniteAlbedoRgb,
            .roughness = surfaceExplorer::felsicGraniteRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite,
        },
        // 2: Coarse siliciclastic lithology (sandstone / arenite / conglomerate).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.72f,
            .intrinsicBrittleness = 0.74f,
            .linearAlbedoRgb = surfaceExplorer::aridSandstoneOchreAlbedoRgb,
            .roughness = surfaceExplorer::aridSandstoneOchreRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary,
        },
        // 3: Fine siliciclastic lithology (siltstone / shale / mudstone).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::fineClasticGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.22f,
            .intrinsicBrittleness = 0.18f,
            .linearAlbedoRgb = surfaceExplorer::aridVariegatedShaleAlbedoRgb,
            .roughness = surfaceExplorer::sedimentaryShaleRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterShaleFine,
        },
        // 4: Carbonate lithology (limestone / dolostone).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.62f,
            .intrinsicBrittleness = 0.64f,
            .linearAlbedoRgb = surfaceExplorer::paleLimestoneChalkAlbedoRgb,
            .roughness = surfaceExplorer::limestoneBedrockRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone,
        },
        // 5: Evaporite lithology (halite / gypsum).
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.18f,
            .intrinsicBrittleness = 0.12f,
            .linearAlbedoRgb = surfaceExplorer::evaporiteSaltPolygonAlbedoRgb,
            .roughness = surfaceExplorer::evaporiteSaltPolygonMaximumRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterEvaporiteSalt,
        },
        // 6: Surface metallic iron / iron-oxide rich lag.
        {
            .grainDensityKilogramsPerCubicMeter =
                simulation::columnStratigraphy::surfaceIronGrainDensityKilogramsPerCubicMeter,
            .intrinsicHardness = 0.90f,
            .intrinsicBrittleness = 0.56f,
            .linearAlbedoRgb = surfaceExplorer::metallicIronCrustAlbedoRgb,
            .roughness = surfaceExplorer::deflationIronLagRoughness,
            .volumetricMatterClass = surfaceVolumetricTerrain::volumetricMatterMaficCrystalline,
        },
    }};

// Reference structural geology, differential erosion, fracture, and surficial repose scaling constants.
inline constexpr double geologicalStackReferenceStrainRatePerSecond = 1.0e-15;
inline constexpr double geologicalStackMaximumNormalizedStrain = 4.0;
inline constexpr double geologicalStackSoftBedHardnessThreshold = 0.45;
inline constexpr double geologicalStackHardBedHardnessThreshold = 0.60;
inline constexpr double geologicalStackDefaultTalusReposeDegrees = 35.0;
inline constexpr double geologicalStackSoilThermalLowerKelvin = 255.0;
inline constexpr double geologicalStackSoilThermalUpperKelvin = 360.0;
inline constexpr double geologicalStackVegetationFullCarbonKilogramsPerSquareMeter = 1.15;
inline constexpr double geologicalStackMinimumHorizonThicknessMeters = 0.10;
inline constexpr double geologicalStackDefaultBasementThicknessMeters = 2'000.0;

} // namespace derivean::engine::terrainArchetypes
