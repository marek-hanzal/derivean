// Cohesive canonical catalog specimen descriptor table (638 lines): defines all 29 lookdev
// turntable, material inventory showcase, and 10x10 km macro landscape presets, camera framing, and CLI lookup.
#pragma once

#include "specimen/schema/CatalogSpecimenDescriptor.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string_view>

namespace derivean::catalog {

inline constexpr std::array<CatalogSpecimenDescriptor, catalogSpecimenCount> catalogSpecimenTable{{
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::RockBoulder,
        .group = CatalogSpecimenGroup::IndividualPieces,
        .identifier = "rock_boulder",
        .displayName = "Standalone Rock Boulder",
        .subtitle = "2-6 m embedded polyhedral megablock",
        .boundingBoxHalfExtentsMeters = {3.2f, 2.4f, 3.2f},
        .plinthRadiusMeters = 4.6f,
        .plinthGridSpacingMeters = 1.0f,
        .defaultCameraDistanceMeters = 11.4f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 23.0f,
        .defaultTargetHeightMeters = 1.40f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::FacetedCliffBlock,
        .group = CatalogSpecimenGroup::IndividualPieces,
        .identifier = "faceted_cliff_block",
        .displayName = "Sharp Faceted Cliff Block",
        .subtitle = "7-plane tilted dip/strike cleavage block",
        .boundingBoxHalfExtentsMeters = {4.2f, 4.0f, 4.2f},
        .plinthRadiusMeters = 6.2f,
        .plinthGridSpacingMeters = 1.0f,
        .defaultCameraDistanceMeters = 16.0f,
        .defaultCameraAzimuthDegrees = 44.0f,
        .defaultCameraElevationDegrees = 25.0f,
        .defaultTargetHeightMeters = 2.65f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::PebbleCobble,
        .group = CatalogSpecimenGroup::IndividualPieces,
        .identifier = "pebble_cobble",
        .displayName = "Pebble & Cobble Cluster",
        .subtitle = "2x2x2 m micro-clutter closeup specimen",
        .boundingBoxHalfExtentsMeters = {1.0f, 0.9f, 1.0f},
        .plinthRadiusMeters = 1.35f,
        .plinthGridSpacingMeters = 0.25f,
        .defaultCameraDistanceMeters = 3.25f,
        .defaultCameraAzimuthDegrees = 36.0f,
        .defaultCameraElevationDegrees = 28.0f,
        .defaultTargetHeightMeters = 0.30f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassTalusScree,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::FracturedPrismColumn,
        .group = CatalogSpecimenGroup::IndividualPieces,
        .identifier = "fractured_prism_column",
        .displayName = "Fractured Hexagonal Prism",
        .subtitle = "Single broken cooling column + cap",
        .boundingBoxHalfExtentsMeters = {2.4f, 3.0f, 2.4f},
        .plinthRadiusMeters = 3.4f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 9.0f,
        .defaultCameraAzimuthDegrees = 34.0f,
        .defaultCameraElevationDegrees = 22.0f,
        .defaultTargetHeightMeters = 1.65f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassMaficCrystalline,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::SandstonePillarTower,
        .group = CatalogSpecimenGroup::LocalLandforms,
        .identifier = "sandstone_pillar_tower",
        .displayName = "Sandstone Pillar Tower",
        .subtitle = "20x24x20 m jointed VolumeStack pillar",
        .boundingBoxHalfExtentsMeters = {10.0f, 12.0f, 10.0f},
        .plinthRadiusMeters = 14.8f,
        .plinthGridSpacingMeters = 2.0f,
        .defaultCameraDistanceMeters = 39.0f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 24.0f,
        .defaultTargetHeightMeters = 8.8f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = true,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::PrismaticColumnCluster,
        .group = CatalogSpecimenGroup::LocalLandforms,
        .identifier = "prismatic_cluster",
        .displayName = "Prismatic Column Cluster",
        .subtitle = "24x18x24 m Panska skala organ pipes",
        .boundingBoxHalfExtentsMeters = {12.0f, 9.0f, 12.0f},
        .plinthRadiusMeters = 17.5f,
        .plinthGridSpacingMeters = 2.0f,
        .defaultCameraDistanceMeters = 38.0f,
        .defaultCameraAzimuthDegrees = 42.0f,
        .defaultCameraElevationDegrees = 28.0f,
        .defaultTargetHeightMeters = 5.4f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassMaficCrystalline,
        .usesVolumeStackLandform = true,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::StratifiedCanyonWall,
        .group = CatalogSpecimenGroup::LocalLandforms,
        .identifier = "stratified_canyon_wall",
        .displayName = "Stratified Canyon Wall",
        .subtitle = "28x20x24 m differential erosion cutout",
        .boundingBoxHalfExtentsMeters = {14.0f, 10.0f, 12.0f},
        .plinthRadiusMeters = 19.5f,
        .plinthGridSpacingMeters = 2.0f,
        .defaultCameraDistanceMeters = 45.0f,
        .defaultCameraAzimuthDegrees = 34.0f,
        .defaultCameraElevationDegrees = 26.0f,
        .defaultTargetHeightMeters = 7.2f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = true,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::RockyRidgeArch,
        .group = CatalogSpecimenGroup::LocalLandforms,
        .identifier = "rocky_ridge_arch",
        .displayName = "Rocky Ridge & Arch",
        .subtitle = "28x22x20 m fin with natural arch window",
        .boundingBoxHalfExtentsMeters = {14.0f, 11.0f, 10.0f},
        .plinthRadiusMeters = 18.5f,
        .plinthGridSpacingMeters = 2.0f,
        .defaultCameraDistanceMeters = 42.0f,
        .defaultCameraAzimuthDegrees = 26.0f,
        .defaultCameraElevationDegrees = 20.0f,
        .defaultTargetHeightMeters = 7.5f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = true,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialSphere,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_sphere",
        .displayName = "Material Sphere",
        .subtitle = "PBR + wetness + slope micro-response",
        .boundingBoxHalfExtentsMeters = {2.0f, 2.0f, 2.0f},
        .plinthRadiusMeters = 2.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 6.0f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 20.0f,
        .defaultTargetHeightMeters = 1.45f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialSlab,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_slab",
        .displayName = "Flat Material Slab",
        .subtitle = "Texture tiling & wet puddle pooling",
        .boundingBoxHalfExtentsMeters = {2.8f, 1.0f, 2.8f},
        .plinthRadiusMeters = 4.2f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 8.8f,
        .defaultCameraAzimuthDegrees = 40.0f,
        .defaultCameraElevationDegrees = 36.0f,
        .defaultTargetHeightMeters = 0.42f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::FracturedMaterialBlock,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "fractured_material_block",
        .displayName = "Fractured Material Block",
        .subtitle = "Strata faces + conjugate joints + puddles",
        .boundingBoxHalfExtentsMeters = {2.4f, 2.4f, 2.4f},
        .plinthRadiusMeters = 3.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 9.2f,
        .defaultCameraAzimuthDegrees = 42.0f,
        .defaultCameraElevationDegrees = 26.0f,
        .defaultTargetHeightMeters = 1.65f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassCarbonateLimestone,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroAlpineMassif,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_alpine_massif",
        .displayName = "Alpine Branching Massif (10×10 km)",
        .subtitle = "Dendritic hero massif, branching spurs, open valley & talus",
        .boundingBoxHalfExtentsMeters = {5000.0f, 1200.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 8400.0f,
        .defaultCameraAzimuthDegrees = 28.0f,
        .defaultCameraElevationDegrees = 24.0f,
        .defaultTargetHeightMeters = 620.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 0U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroErodedHighlands,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_eroded_highlands",
        .displayName = "Broad Eroded Highlands (10×10 km)",
        .subtitle = "Wide walkable ridgeways, upland shoulders & carved cirques",
        .boundingBoxHalfExtentsMeters = {5000.0f, 950.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 8400.0f,
        .defaultCameraAzimuthDegrees = 22.0f,
        .defaultCameraElevationDegrees = 24.0f,
        .defaultTargetHeightMeters = 560.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 1U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroFaultedTableland,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_faulted_tableland",
        .displayName = "Faulted Tableland Massif (10×10 km)",
        .subtitle = "Tilted tabular benches, stepped fault scarps & gorges",
        .boundingBoxHalfExtentsMeters = {5000.0f, 950.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 8400.0f,
        .defaultCameraAzimuthDegrees = 32.0f,
        .defaultCameraElevationDegrees = 25.0f,
        .defaultTargetHeightMeters = 560.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 2U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroCalderaCone,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_caldera_cone",
        .displayName = "Caldera Cone Massif (10×10 km)",
        .subtitle = "Stratocone, breached summit caldera, inner cone & barrancos",
        .boundingBoxHalfExtentsMeters = {5000.0f, 1000.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 8200.0f,
        .defaultCameraAzimuthDegrees = 26.0f,
        .defaultCameraElevationDegrees = 27.0f,
        .defaultTargetHeightMeters = 640.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassMaficCrystalline,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 3U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroAlluvialBasin,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_alluvial_basin",
        .displayName = "Alluvial Valley & Delta (10×10 km)",
        .subtitle = "Meandering terraced river floodplain, tributaries & delta",
        .boundingBoxHalfExtentsMeters = {5000.0f, 480.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7900.0f,
        .defaultCameraAzimuthDegrees = 20.0f,
        .defaultCameraElevationDegrees = 28.0f,
        .defaultTargetHeightMeters = 175.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSoilClayLoam,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 4U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroCoastalHeadland,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_coastal_headland",
        .displayName = "Coastal Cliffs & Embayments (10×10 km)",
        .subtitle = "Wave-cut headland cliffs, sandy bays, spits & dunes",
        .boundingBoxHalfExtentsMeters = {5000.0f, 440.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7600.0f,
        .defaultCameraAzimuthDegrees = 18.0f,
        .defaultCameraElevationDegrees = 26.0f,
        .defaultTargetHeightMeters = 175.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandstoneSedimentary,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 5U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroAeolianDunes,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_aeolian_dunes",
        .displayName = "Aeolian Dune Field (10×10 km)",
        .subtitle = "Composite megadune chains, slip-faces & hamada inselbergs",
        .boundingBoxHalfExtentsMeters = {5000.0f, 380.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7400.0f,
        .defaultCameraAzimuthDegrees = -54.0f,
        .defaultCameraElevationDegrees = 23.0f,
        .defaultTargetHeightMeters = 165.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSandAeolian,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 6U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroEffusiveFissure,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_effusive_fissure",
        .displayName = "Fissure Flows & Landslide (10×10 km)",
        .subtitle = "Smooth viscous fissure lobes, tephra drape & arcuate landslide",
        .boundingBoxHalfExtentsMeters = {5000.0f, 680.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7900.0f,
        .defaultCameraAzimuthDegrees = 18.0f,
        .defaultCameraElevationDegrees = 27.0f,
        .defaultTargetHeightMeters = 415.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassMaficCrystalline,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 7U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroSolubleTowers,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_soluble_towers",
        .displayName = "Dissolution Towers & Sinkholes (10×10 km)",
        .subtitle = "Standalone sugarloaf towers, sinkhole plateau & meandering plain",
        .boundingBoxHalfExtentsMeters = {5000.0f, 480.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7700.0f,
        .defaultCameraAzimuthDegrees = 14.0f,
        .defaultCameraElevationDegrees = 25.0f,
        .defaultTargetHeightMeters = 210.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassCarbonateLimestone,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 8U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroExfoliationDome,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_exfoliation_dome",
        .displayName = "Exfoliation Dome & Frost Scarps (10×10 km)",
        .subtitle = "Towering vaulted monolith dome, sheer cliff, shells & U-trough",
        .boundingBoxHalfExtentsMeters = {5000.0f, 1050.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7000.0f,
        .defaultCameraAzimuthDegrees = -50.0f,
        .defaultCameraElevationDegrees = 19.0f,
        .defaultTargetHeightMeters = 455.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 9U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroAlpineFaultGorge,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_alpine_fault_gorge",
        .displayName = "Alpine Fault Gorge & Landslide (10×10 km)",
        .subtitle = "Twin alpine massifs, deep fault V-gorge & Bergsturz debris lobe",
        .boundingBoxHalfExtentsMeters = {5000.0f, 1150.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 8200.0f,
        .defaultCameraAzimuthDegrees = 18.0f,
        .defaultCameraElevationDegrees = 25.0f,
        .defaultTargetHeightMeters = 580.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIgneousGranite,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 10U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MacroRollingFoothills,
        .group = CatalogSpecimenGroup::MacroLandscapes,
        .identifier = "macro_rolling_foothills",
        .displayName = "Rolling Foothills (10×10 km)",
        .subtitle = "Undulating pastoral hills climbing into back-horizon ridges",
        .boundingBoxHalfExtentsMeters = {5000.0f, 420.0f, 5000.0f},
        .plinthRadiusMeters = 5000.0f,
        .plinthGridSpacingMeters = 500.0f,
        .defaultCameraDistanceMeters = 7800.0f,
        .defaultCameraAzimuthDegrees = 20.0f,
        .defaultCameraElevationDegrees = 22.0f,
        .defaultTargetHeightMeters = 240.0f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassSoilClayLoam,
        .usesVolumeStackLandform = false,
        .isMacroLandscape = true,
        .macroReliefRegimeIndex = 11U,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialMetamorphicGneiss,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_metamorphic_gneiss",
        .displayName = "Metamorphic Gneiss Block",
        .subtitle = "Foliated felsic-mafic metamorphic cleavage & bands",
        .boundingBoxHalfExtentsMeters = {2.4f, 2.4f, 2.4f},
        .plinthRadiusMeters = 3.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 9.2f,
        .defaultCameraAzimuthDegrees = 42.0f,
        .defaultCameraElevationDegrees = 26.0f,
        .defaultTargetHeightMeters = 1.65f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassMetamorphicGneiss,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialCarbonaceousCoal,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_carbonaceous_coal",
        .displayName = "Carbonaceous Coal Seam",
        .subtitle = "Lustrous cleat-fractured dark carbonaceous block",
        .boundingBoxHalfExtentsMeters = {2.4f, 2.4f, 2.4f},
        .plinthRadiusMeters = 3.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 9.2f,
        .defaultCameraAzimuthDegrees = 42.0f,
        .defaultCameraElevationDegrees = 26.0f,
        .defaultTargetHeightMeters = 1.65f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassCarbonaceousCoalSeam,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialIronHematite,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_iron_hematite",
        .displayName = "Iron Oxide Hematite Ore",
        .subtitle = "Specular banded iron formation (metallic 0.45)",
        .boundingBoxHalfExtentsMeters = {2.0f, 2.0f, 2.0f},
        .plinthRadiusMeters = 2.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 6.0f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 20.0f,
        .defaultTargetHeightMeters = 1.45f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassIronOxideHematite,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialCopperSulfide,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_copper_sulfide",
        .displayName = "Copper Sulfide Ore",
        .subtitle = "Chalcopyrite-bornite conductor luster (metallic 0.58)",
        .boundingBoxHalfExtentsMeters = {2.0f, 2.0f, 2.0f},
        .plinthRadiusMeters = 2.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 6.0f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 20.0f,
        .defaultTargetHeightMeters = 1.45f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassCopperSulfideOre,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialNativeMetalVein,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_native_metal_vein",
        .displayName = "Native Metal Quartz Vein",
        .subtitle = "Hydrothermal native-metal shoot (metallic 0.85)",
        .boundingBoxHalfExtentsMeters = {2.0f, 2.0f, 2.0f},
        .plinthRadiusMeters = 2.8f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 6.0f,
        .defaultCameraAzimuthDegrees = 38.0f,
        .defaultCameraElevationDegrees = 20.0f,
        .defaultTargetHeightMeters = 1.45f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassNativeMetalQuartzVein,
        .usesVolumeStackLandform = false,
    },
    CatalogSpecimenDescriptor{
        .kind = CatalogSpecimenKind::MaterialRiverCobble,
        .group = CatalogSpecimenGroup::MaterialSpecimens,
        .identifier = "material_river_cobble",
        .displayName = "River Cobble & Gravel Slab",
        .subtitle = "Rounded alluvial valley-floor clasts & pores",
        .boundingBoxHalfExtentsMeters = {2.8f, 1.0f, 2.8f},
        .plinthRadiusMeters = 4.2f,
        .plinthGridSpacingMeters = 0.5f,
        .defaultCameraDistanceMeters = 8.8f,
        .defaultCameraAzimuthDegrees = 40.0f,
        .defaultCameraElevationDegrees = 36.0f,
        .defaultTargetHeightMeters = 0.42f,
        .defaultMatterClass = engine::surfaceExplorer::surfaceMatterClassRiverCobbleGravel,
        .usesVolumeStackLandform = false,
    },
}};

[[nodiscard]] inline const CatalogSpecimenDescriptor& lookupCatalogSpecimen(CatalogSpecimenKind kind) noexcept {
    const auto index = static_cast<std::size_t>(kind);
    return catalogSpecimenTable[index < catalogSpecimenTable.size() ? index : 0U];
}

struct CatalogSpecimenAliasEntry {
    engine::stringIdentifier::StringIdentifier aliasIdentifier{};
    std::string_view aliasText{};
    CatalogSpecimenKind kind = CatalogSpecimenKind::RockBoulder;
};

[[nodiscard]] consteval CatalogSpecimenAliasEntry makeCatalogSpecimenAlias(std::string_view aliasText,
                                                                           CatalogSpecimenKind kind) noexcept {
    return CatalogSpecimenAliasEntry{
        .aliasIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier(aliasText),
        .aliasText = aliasText,
        .kind = kind,
    };
}

inline constexpr std::array<CatalogSpecimenAliasEntry, 38U> catalogSpecimenAliases{{
    makeCatalogSpecimenAlias("macro_mountain_range", CatalogSpecimenKind::MacroAlpineMassif),
    makeCatalogSpecimenAlias("alpine", CatalogSpecimenKind::MacroAlpineMassif),
    makeCatalogSpecimenAlias("highlands", CatalogSpecimenKind::MacroErodedHighlands),
    makeCatalogSpecimenAlias("tableland", CatalogSpecimenKind::MacroFaultedTableland),
    makeCatalogSpecimenAlias("caldera", CatalogSpecimenKind::MacroCalderaCone),
    makeCatalogSpecimenAlias("caldera_cone", CatalogSpecimenKind::MacroCalderaCone),
    makeCatalogSpecimenAlias("stratocone", CatalogSpecimenKind::MacroCalderaCone),
    makeCatalogSpecimenAlias("alluvial", CatalogSpecimenKind::MacroAlluvialBasin),
    makeCatalogSpecimenAlias("fluvial", CatalogSpecimenKind::MacroAlluvialBasin),
    makeCatalogSpecimenAlias("alluvial_basin", CatalogSpecimenKind::MacroAlluvialBasin),
    makeCatalogSpecimenAlias("delta", CatalogSpecimenKind::MacroAlluvialBasin),
    makeCatalogSpecimenAlias("coastal", CatalogSpecimenKind::MacroCoastalHeadland),
    makeCatalogSpecimenAlias("headland", CatalogSpecimenKind::MacroCoastalHeadland),
    makeCatalogSpecimenAlias("coastal_headland", CatalogSpecimenKind::MacroCoastalHeadland),
    makeCatalogSpecimenAlias("cliffs", CatalogSpecimenKind::MacroCoastalHeadland),
    makeCatalogSpecimenAlias("dunes", CatalogSpecimenKind::MacroAeolianDunes),
    makeCatalogSpecimenAlias("aeolian", CatalogSpecimenKind::MacroAeolianDunes),
    makeCatalogSpecimenAlias("aeolian_dunes", CatalogSpecimenKind::MacroAeolianDunes),
    makeCatalogSpecimenAlias("erg", CatalogSpecimenKind::MacroAeolianDunes),
    makeCatalogSpecimenAlias("effusive", CatalogSpecimenKind::MacroEffusiveFissure),
    makeCatalogSpecimenAlias("fissure", CatalogSpecimenKind::MacroEffusiveFissure),
    makeCatalogSpecimenAlias("effusive_fissure", CatalogSpecimenKind::MacroEffusiveFissure),
    makeCatalogSpecimenAlias("karst", CatalogSpecimenKind::MacroSolubleTowers),
    makeCatalogSpecimenAlias("dissolution", CatalogSpecimenKind::MacroSolubleTowers),
    makeCatalogSpecimenAlias("towers", CatalogSpecimenKind::MacroSolubleTowers),
    makeCatalogSpecimenAlias("soluble_towers", CatalogSpecimenKind::MacroSolubleTowers),
    makeCatalogSpecimenAlias("exfoliation", CatalogSpecimenKind::MacroExfoliationDome),
    makeCatalogSpecimenAlias("dome", CatalogSpecimenKind::MacroExfoliationDome),
    makeCatalogSpecimenAlias("periglacial", CatalogSpecimenKind::MacroExfoliationDome),
    makeCatalogSpecimenAlias("exfoliation_dome", CatalogSpecimenKind::MacroExfoliationDome),
    makeCatalogSpecimenAlias("alpine_gorge", CatalogSpecimenKind::MacroAlpineFaultGorge),
    makeCatalogSpecimenAlias("gorge", CatalogSpecimenKind::MacroAlpineFaultGorge),
    makeCatalogSpecimenAlias("bergsturz", CatalogSpecimenKind::MacroAlpineFaultGorge),
    makeCatalogSpecimenAlias("alpine_fault_gorge", CatalogSpecimenKind::MacroAlpineFaultGorge),
    makeCatalogSpecimenAlias("fault_gorge", CatalogSpecimenKind::MacroAlpineFaultGorge),
    makeCatalogSpecimenAlias("foothills", CatalogSpecimenKind::MacroRollingFoothills),
    makeCatalogSpecimenAlias("hills", CatalogSpecimenKind::MacroRollingFoothills),
    makeCatalogSpecimenAlias("rolling_foothills", CatalogSpecimenKind::MacroRollingFoothills),
}};

inline constexpr std::array<engine::stringIdentifier::StringIdentifier, catalogSpecimenCount>
    catalogSpecimenStringIdentifiers = []() constexpr {
        std::array<engine::stringIdentifier::StringIdentifier, catalogSpecimenCount> identifiers{};
        for (std::size_t index = 0U; index < catalogSpecimenCount; ++index) {
            identifiers[index] = engine::stringIdentifier::hashStringIdentifier(catalogSpecimenTable[index].identifier);
        }
        return identifiers;
    }();

static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    catalogSpecimenTable,
    [](const CatalogSpecimenDescriptor& descriptor) noexcept {
        return engine::stringIdentifier::hashStringIdentifier(descriptor.identifier);
    },
    [](const CatalogSpecimenDescriptor& descriptor) noexcept {
        return descriptor.identifier;
    }));
static_assert(engine::stringIdentifier::verifyUniqueStringIdentifierTable(
    catalogSpecimenAliases,
    [](const CatalogSpecimenAliasEntry& entry) noexcept {
        return entry.aliasIdentifier;
    },
    [](const CatalogSpecimenAliasEntry& entry) noexcept {
        return entry.aliasText;
    }));
static_assert([]() constexpr {
    for (const CatalogSpecimenAliasEntry& aliasEntry : catalogSpecimenAliases) {
        for (const engine::stringIdentifier::StringIdentifier canonicalIdentifier : catalogSpecimenStringIdentifiers) {
            if (aliasEntry.aliasIdentifier == canonicalIdentifier) {
                return false;
            }
        }
    }
    return true;
}());

[[nodiscard]] constexpr std::optional<CatalogSpecimenKind> findCatalogSpecimenByStringIdentifier(
    engine::stringIdentifier::StringIdentifier identifier) noexcept {
    for (const CatalogSpecimenAliasEntry& aliasEntry : catalogSpecimenAliases) {
        if (aliasEntry.aliasIdentifier == identifier) {
            return aliasEntry.kind;
        }
    }
    for (std::size_t index = 0U; index < catalogSpecimenCount; ++index) {
        if (catalogSpecimenStringIdentifiers[index] == identifier) {
            return catalogSpecimenTable[index].kind;
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline std::optional<CatalogSpecimenKind> findCatalogSpecimenByIdentifier(
    std::string_view identifier) noexcept {
    const engine::stringIdentifier::StringIdentifier targetIdentifier =
        engine::stringIdentifier::hashStringIdentifier(identifier);
    for (const CatalogSpecimenAliasEntry& aliasEntry : catalogSpecimenAliases) {
        if (aliasEntry.aliasIdentifier == targetIdentifier && aliasEntry.aliasText == identifier) {
            return aliasEntry.kind;
        }
    }
    for (std::size_t index = 0U; index < catalogSpecimenCount; ++index) {
        if (catalogSpecimenStringIdentifiers[index] == targetIdentifier &&
            catalogSpecimenTable[index].identifier == identifier) {
            return catalogSpecimenTable[index].kind;
        }
    }
    return std::nullopt;
}

} // namespace derivean::catalog
