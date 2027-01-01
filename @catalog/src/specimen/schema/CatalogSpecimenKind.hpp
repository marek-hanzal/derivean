#pragma once

#include <cstdint>

namespace derivean::catalog {

enum class CatalogSpecimenGroup : std::uint32_t {
    IndividualPieces = 0U,
    LocalLandforms = 1U,
    MaterialSpecimens = 2U,
    MacroLandscapes = 3U,
};

enum class CatalogSpecimenKind : std::uint32_t {
    RockBoulder = 0U,
    FacetedCliffBlock = 1U,
    PebbleCobble = 2U,
    FracturedPrismColumn = 3U,
    SandstonePillarTower = 4U,
    PrismaticColumnCluster = 5U,
    StratifiedCanyonWall = 6U,
    RockyRidgeArch = 7U,
    MaterialSphere = 8U,
    MaterialSlab = 9U,
    FracturedMaterialBlock = 10U,
    MacroAlpineMassif = 11U,
    MacroErodedHighlands = 12U,
    MacroFaultedTableland = 13U,
    MacroCalderaCone = 14U,
    MacroAlluvialBasin = 15U,
    MacroCoastalHeadland = 16U,
    MacroAeolianDunes = 17U,
    MacroEffusiveFissure = 18U,
    MacroSolubleTowers = 19U,
    MacroExfoliationDome = 20U,
    MacroAlpineFaultGorge = 21U,
    MacroRollingFoothills = 22U,
    MaterialMetamorphicGneiss = 23U,
    MaterialCarbonaceousCoal = 24U,
    MaterialIronHematite = 25U,
    MaterialCopperSulfide = 26U,
    MaterialNativeMetalVein = 27U,
    MaterialRiverCobble = 28U,
};

inline constexpr std::uint32_t catalogSpecimenCount = 29U;

enum class CatalogLightingPreset : std::uint32_t {
    Noon = 0U,
    GoldenHour = 1U,
    Backlight = 2U,
    Custom = 3U,
};

} // namespace derivean::catalog
