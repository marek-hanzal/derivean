// Cohesive 51-material planetary petrology, hydrology, granular, and rheology catalog (285 lines).
#include "material/fn/MaterialCatalog.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::material {

namespace {

// Helper builders keep every material entry concise, readable, and strictly non-abbreviated.
constexpr MaterialProperties makeIgneousRock(
    std::string_view displayName,
    std::uint32_t colorHex,
    double roughness,
    double density,
    double strengthMegapascals,
    double frictionDegrees,
    double thermalConductivity,
    double heatCapacity,
    double solidusKelvin,
    double liquidusKelvin,
    double vftConstantA,
    double vftConstantB,
    double vftConstantC
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Igneous;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = colorHex;
    properties.surfaceRoughness = roughness;
    properties.thermalEmissivity = 0.94;
    properties.referenceDensityKilogramsPerCubicMeter = density;
    properties.thermalExpansionPerKelvin = 3.0e-5;
    properties.compressiveStrengthMegapascals = strengthMegapascals;
    properties.cohesionKilopascals = strengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionDegrees;
    properties.slidingFrictionCoefficient = 0.78;
    properties.loadCapacityKilograms = strengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionDegrees + 12.0);
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-9;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivity;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = heatCapacity;
    properties.solidusTemperatureKelvin = solidusKelvin;
    properties.liquidusTemperatureKelvin = liquidusKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 4.0e5;
    properties.vogelFulcherConstantA = vftConstantA;
    properties.vogelFulcherConstantB = vftConstantB;
    properties.vogelFulcherConstantC = vftConstantC;
    properties.surfaceTensionNewtonsPerMeter = 0.36;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

constexpr MaterialProperties makeRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t colorHex,
    double roughness,
    double density,
    double strengthMegapascals,
    double frictionDegrees,
    double porosity,
    double hydraulicConductivity,
    double thermalConductivity,
    double heatCapacity,
    double solidusKelvin,
    double liquidusKelvin
) noexcept {
    MaterialProperties properties = makeIgneousRock(
        displayName, colorHex, roughness, density, strengthMegapascals, frictionDegrees,
        thermalConductivity, heatCapacity, solidusKelvin, liquidusKelvin, -4.55, 7200.0, 560.0
    );
    properties.origin = origin;
    properties.porosityFraction = porosity;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivity;
    return properties;
}

constexpr MaterialProperties makeGranular(
    std::string_view displayName,
    std::uint32_t colorHex,
    double roughness,
    double density,
    double frictionDegrees,
    double cohesionKilopascals,
    double porosity,
    double hydraulicConductivity,
    double thermalConductivity,
    double heatCapacity,
    double solidusKelvin,
    double liquidusKelvin,
    double grainSizeMeters
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Unconsolidated;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = colorHex;
    properties.surfaceRoughness = roughness;
    properties.thermalEmissivity = 0.92;
    properties.referenceDensityKilogramsPerCubicMeter = density;
    properties.thermalExpansionPerKelvin = 2.0e-5;
    properties.cohesionKilopascals = cohesionKilopascals;
    properties.frictionAngleDegrees = frictionDegrees;
    properties.slidingFrictionCoefficient = 0.62;
    properties.loadCapacityKilograms = std::max(6.0, density * 0.015);
    properties.stableSlopeDegrees = frictionDegrees;
    properties.porosityFraction = porosity;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivity;
    properties.referenceTemperatureKelvin = 285.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivity;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = heatCapacity;
    properties.solidusTemperatureKelvin = solidusKelvin;
    properties.liquidusTemperatureKelvin = liquidusKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 3.5e5;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = grainSizeMeters;
    return properties;
}

constexpr MaterialProperties makeLiquid(
    std::string_view displayName,
    RheologyModel rheologyModel,
    std::uint32_t colorHex,
    double roughness,
    double transparency,
    double density,
    double referenceTemperatureKelvin,
    double thermalConductivity,
    double heatCapacity,
    double solidusKelvin,
    double liquidusKelvin,
    double latentHeatFusion,
    double referenceViscosity,
    double surfaceTension,
    double vftA,
    double vftB,
    double vftC
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Liquid;
    properties.origin = MaterialOrigin::Fluid;
    properties.rheologyModel = rheologyModel;
    properties.drySurfaceColorHex = colorHex;
    properties.surfaceRoughness = roughness;
    properties.thermalEmissivity = 0.95;
    properties.transparencyFactor = transparency;
    properties.referenceDensityKilogramsPerCubicMeter = density;
    properties.thermalExpansionPerKelvin = (rheologyModel == RheologyModel::NewtonianFluid) ? 2.1e-4 : 3.0e-5;
    properties.frictionAngleDegrees = 0.0;
    properties.slidingFrictionCoefficient = 0.0;
    properties.referenceTemperatureKelvin = referenceTemperatureKelvin;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivity;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = heatCapacity;
    properties.solidusTemperatureKelvin = solidusKelvin;
    properties.liquidusTemperatureKelvin = liquidusKelvin;
    properties.latentHeatFusionJoulesPerKilogram = latentHeatFusion;
    properties.referenceDynamicViscosityPascalSeconds = referenceViscosity;
    properties.vogelFulcherConstantA = vftA;
    properties.vogelFulcherConstantB = vftB;
    properties.vogelFulcherConstantC = vftC;
    properties.surfaceTensionNewtonsPerMeter = surfaceTension;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Physical properties grounded in Schon (2015), Solomatov (2000), Giordano et al. (2008), and IAPWS (2008).
constexpr std::array<MaterialProperties, static_cast<std::size_t>(MaterialIdentifier::BaseMaterialCount)> buildBaseCatalog() noexcept {
    std::array<MaterialProperties, static_cast<std::size_t>(MaterialIdentifier::BaseMaterialCount)> catalog{};
    auto set = [&](MaterialIdentifier identifier, const MaterialProperties& properties) {
        catalog[static_cast<std::size_t>(identifier)] = properties;
    };

    // 0: Air (Gas)
    MaterialProperties air{};
    air.displayName = "Air";
    air.phase = MaterialPhase::Gas;
    air.origin = MaterialOrigin::Void;
    air.rheologyModel = RheologyModel::NewtonianFluid;
    air.drySurfaceColorHex = 0x87b7e5U;
    air.surfaceRoughness = 0.0;
    air.thermalEmissivity = 0.0;
    air.transparencyFactor = 1.0;
    air.referenceDensityKilogramsPerCubicMeter = 1.225;
    air.specificHeatCapacityJoulesPerKilogramKelvin = 1005.0;
    air.thermalConductivityWattsPerMeterKelvin = 0.026;
    air.referenceDynamicViscosityPascalSeconds = 1.81e-5;
    set(MaterialIdentifier::Air, air);

    // Organic & unconsolidated surface materials
    set(MaterialIdentifier::Moss, makeGranular("Moss", 0x4b6e35U, 0.96, 450.0, 42.0, 2.0, 0.65, 1.0e-4, 0.25, 1800.0, 0.0, 0.0, 2.0e-3));
    set(MaterialIdentifier::Soil, makeGranular("Soil", 0x5c432dU, 0.96, 1450.0, 34.0, 5.0, 0.42, 2.0e-5, 0.60, 1100.0, 1400.0, 1750.0, 2.0e-4));
    set(MaterialIdentifier::Clay, makeGranular("Clay", 0x8c6d53U, 0.90, 1750.0, 24.0, 18.0, 0.45, 1.0e-8, 0.90, 920.0, 1350.0, 1700.0, 2.0e-6));
    set(MaterialIdentifier::Shale, makeRock("Shale", MaterialOrigin::Sedimentary, 0x50545aU, 0.88, 2450.0, 45.0, 32.0, 0.06, 1.0e-11, 1.6, 860.0, 1300.0, 1650.0));
    set(MaterialIdentifier::Chalk, makeRock("Chalk", MaterialOrigin::Sedimentary, 0xd8d5c8U, 0.94, 2100.0, 25.0, 34.0, 0.30, 1.0e-6, 1.2, 850.0, 1500.0, 1800.0));
    set(MaterialIdentifier::Basalt, makeIgneousRock("Basalt", 0x3b3d42U, 0.84, 2950.0, 180.0, 48.0, 1.8, 860.0, 1320.0, 1520.0, -4.55, 5800.0, 580.0));
    set(MaterialIdentifier::Timber, makeRock("Timber", MaterialOrigin::Organic, 0x735135U, 0.90, 650.0, 45.0, 35.0, 0.45, 1.0e-7, 0.14, 1700.0, 0.0, 0.0));
    set(MaterialIdentifier::Leaf, makeGranular("Leaf", 0x3d6b2eU, 0.94, 280.0, 36.0, 0.5, 0.70, 5.0e-4, 0.15, 2200.0, 0.0, 0.0, 1.0e-2));
    set(MaterialIdentifier::Bedrock, makeIgneousRock("Bedrock", 0x2c2f36U, 0.86, 3050.0, 240.0, 52.0, 3.0, 820.0, 1400.0, 1950.0, -4.55, 6200.0, 580.0));
    set(MaterialIdentifier::Sand, makeGranular("Sand", 0xc3a478U, 0.98, 1600.0, 33.0, 0.0, 0.35, 1.0e-4, 0.30, 830.0, 1450.0, 1900.0, 5.0e-4));
    set(MaterialIdentifier::Water, makeLiquid("Water", RheologyModel::NewtonianFluid, 0x2f939bU, 0.12, 0.78, 998.0, 293.15, 0.598, 4182.0, 273.15, 273.15, 3.34e5, 1.002e-3, 0.0728, 0.0, 0.0, 0.0));

    // Igneous & metamorphic core rocks
    set(MaterialIdentifier::Granite, makeIgneousRock("Granite", 0x9b948bU, 0.80, 2680.0, 160.0, 48.0, 2.9, 790.0, 980.0, 1320.0, -4.55, 9200.0, 520.0));
    set(MaterialIdentifier::Gneiss, makeRock("Gneiss", MaterialOrigin::Metamorphic, 0x767470U, 0.82, 2750.0, 175.0, 47.0, 0.008, 1.0e-10, 2.8, 800.0, 1020.0, 1380.0));
    set(MaterialIdentifier::Schist, makeRock("Schist", MaterialOrigin::Metamorphic, 0x62666bU, 0.84, 2700.0, 95.0, 38.0, 0.02, 1.0e-9, 2.4, 820.0, 1050.0, 1420.0));
    set(MaterialIdentifier::Quartzite, makeRock("Quartzite", MaterialOrigin::Metamorphic, 0xc7c2b8U, 0.76, 2650.0, 240.0, 52.0, 0.005, 1.0e-11, 5.2, 740.0, 1600.0, 1980.0));
    set(MaterialIdentifier::Marble, makeRock("Marble", MaterialOrigin::Metamorphic, 0xe3dfd6U, 0.65, 2710.0, 110.0, 44.0, 0.01, 1.0e-10, 2.7, 860.0, 1500.0, 1780.0));
    set(MaterialIdentifier::Andesite, makeIgneousRock("Andesite", 0x5c5e63U, 0.83, 2740.0, 155.0, 46.0, 2.1, 840.0, 1180.0, 1460.0, -4.55, 7200.0, 550.0));
    set(MaterialIdentifier::Tuff, makeRock("Tuff", MaterialOrigin::Igneous, 0x8e8373U, 0.94, 1850.0, 30.0, 36.0, 0.28, 1.0e-6, 1.0, 880.0, 1150.0, 1450.0));
    set(MaterialIdentifier::Peridotite, makeIgneousRock("Peridotite", 0x4f5a34U, 0.82, 3300.0, 200.0, 50.0, 4.0, 1200.0, 1400.0, 2000.0, -4.55, 5200.0, 580.0));

    // Sedimentary rocks
    set(MaterialIdentifier::Sandstone, makeRock("Sandstone", MaterialOrigin::Sedimentary, 0xb89a6eU, 0.90, 2320.0, 75.0, 40.0, 0.16, 1.0e-5, 2.3, 830.0, 1450.0, 1880.0));
    set(MaterialIdentifier::Conglomerate, makeRock("Conglomerate", MaterialOrigin::Sedimentary, 0x8f7c66U, 0.92, 2380.0, 65.0, 42.0, 0.14, 2.0e-5, 2.0, 840.0, 1420.0, 1820.0));
    set(MaterialIdentifier::Mudstone, makeRock("Mudstone", MaterialOrigin::Sedimentary, 0x6b6054U, 0.90, 2350.0, 38.0, 30.0, 0.10, 1.0e-10, 1.5, 880.0, 1320.0, 1680.0));
    set(MaterialIdentifier::Limestone, makeRock("Limestone", MaterialOrigin::Sedimentary, 0xc4beaeU, 0.84, 2560.0, 95.0, 42.0, 0.08, 1.0e-7, 2.2, 840.0, 1500.0, 1820.0));
    set(MaterialIdentifier::RockSalt, makeRock("Rock Salt", MaterialOrigin::Sedimentary, 0xebe6dfU, 0.62, 2160.0, 28.0, 34.0, 0.01, 1.0e-12, 5.5, 860.0, 1074.0, 1080.0));
    set(MaterialIdentifier::Coal, makeRock("Coal", MaterialOrigin::Organic, 0x222326U, 0.72, 1380.0, 22.0, 32.0, 0.06, 1.0e-8, 0.28, 1260.0, 0.0, 0.0));

    // Granular regolith, sediments, snow & ice
    set(MaterialIdentifier::Scree, makeGranular("Scree", 0x6c6a66U, 0.95, 1750.0, 37.0, 0.0, 0.38, 1.0e-2, 0.80, 830.0, 1350.0, 1750.0, 5.0e-2));
    set(MaterialIdentifier::Gravel, makeGranular("Gravel", 0x807c75U, 0.95, 1720.0, 36.0, 0.0, 0.34, 5.0e-3, 0.70, 830.0, 1380.0, 1780.0, 1.0e-2));
    set(MaterialIdentifier::Silt, makeGranular("Silt", 0x9c8b75U, 0.95, 1550.0, 29.0, 2.0, 0.42, 5.0e-6, 0.50, 860.0, 1400.0, 1800.0, 3.0e-5));
    set(MaterialIdentifier::Till, makeGranular("Glacial Till", 0x7a756cU, 0.94, 1850.0, 35.0, 8.0, 0.28, 1.0e-6, 1.00, 850.0, 1380.0, 1780.0, 2.0e-3));
    set(MaterialIdentifier::Regolith, makeGranular("Regolith", 0x736c63U, 0.96, 1650.0, 35.0, 1.5, 0.38, 5.0e-5, 0.45, 840.0, 1350.0, 1750.0, 1.0e-3));
    set(MaterialIdentifier::Snow, makeGranular("Snow", 0xf4f7faU, 0.95, 350.0, 38.0, 1.0, 0.60, 1.0e-4, 0.25, 2090.0, 273.15, 273.15, 1.0e-3));
    set(MaterialIdentifier::Ice, makeRock("Ice", MaterialOrigin::Fluid, 0xbfe3f2U, 0.22, 917.0, 8.0, 26.0, 0.01, 1.0e-11, 2.22, 2090.0, 273.15, 273.15));
    catalog[static_cast<std::size_t>(MaterialIdentifier::Ice)].transparencyFactor = 0.42;

    // Generic silicate magma + specialized igneous/volcanic/hydrothermal rocks
    set(MaterialIdentifier::SilicateMagma, makeLiquid("Silicate Magma", RheologyModel::VogelFulcherTammannMelt, 0xff6a1aU, 0.50, 0.0, 2900.0, 2200.0, 1.5, 1200.0, 1400.0, 1750.0, 4.0e5, 0.05, 0.36, -4.55, 5200.0, 580.0));
    set(MaterialIdentifier::Kimberlite, makeIgneousRock("Kimberlite", 0x3f474dU, 0.86, 2880.0, 140.0, 45.0, 2.4, 880.0, 1320.0, 1680.0, -4.55, 5400.0, 580.0));
    set(MaterialIdentifier::IronFormation, makeRock("Iron Formation", MaterialOrigin::Sedimentary, 0x6b2f26U, 0.78, 3600.0, 210.0, 48.0, 0.02, 1.0e-10, 4.5, 680.0, 1500.0, 1810.0));
    set(MaterialIdentifier::OreVein, makeRock("Ore Vein", MaterialOrigin::Metamorphic, 0x8f7742U, 0.60, 4100.0, 145.0, 46.0, 0.02, 1.0e-9, 5.0, 620.0, 1350.0, 1680.0));
    set(MaterialIdentifier::Sinter, makeRock("Silica Sinter", MaterialOrigin::Sedimentary, 0xd9d2c5U, 0.88, 1950.0, 35.0, 38.0, 0.25, 1.0e-5, 1.1, 840.0, 1550.0, 1900.0));
    set(MaterialIdentifier::Travertine, makeRock("Travertine", MaterialOrigin::Sedimentary, 0xd4c3a3U, 0.85, 2250.0, 55.0, 40.0, 0.18, 2.0e-5, 1.7, 850.0, 1500.0, 1800.0));
    set(MaterialIdentifier::Ignimbrite, makeIgneousRock("Ignimbrite", 0x998b7cU, 0.90, 2150.0, 65.0, 41.0, 1.4, 860.0, 1080.0, 1380.0, -4.55, 8800.0, 530.0));
    set(MaterialIdentifier::Hyaloclastite, makeIgneousRock("Hyaloclastite", 0x4a433dU, 0.92, 2200.0, 42.0, 38.0, 1.2, 880.0, 1300.0, 1520.0, -4.55, 5800.0, 580.0));
    set(MaterialIdentifier::PillowLava, makeIgneousRock("Pillow Lava", 0x33363bU, 0.80, 2900.0, 165.0, 46.0, 1.8, 860.0, 1320.0, 1520.0, -4.55, 5800.0, 580.0));
    set(MaterialIdentifier::LapilliTuff, makeRock("Lapilli Tuff", MaterialOrigin::Igneous, 0x786e64U, 0.95, 1750.0, 24.0, 36.0, 0.32, 5.0e-5, 0.9, 880.0, 1180.0, 1480.0));
    set(MaterialIdentifier::VolcanicAsh, makeGranular("Volcanic Ash", 0x6b6966U, 0.97, 1100.0, 34.0, 1.0, 0.52, 2.0e-5, 0.35, 860.0, 1150.0, 1450.0, 1.0e-4));
    set(MaterialIdentifier::BakedEarth, makeRock("Baked Earth", MaterialOrigin::Metamorphic, 0x8f4c35U, 0.92, 1900.0, 32.0, 38.0, 0.20, 1.0e-6, 1.1, 880.0, 1350.0, 1700.0));
    set(MaterialIdentifier::Hornfels, makeRock("Hornfels", MaterialOrigin::Metamorphic, 0x454347U, 0.78, 2800.0, 210.0, 50.0, 0.008, 1.0e-11, 2.6, 820.0, 1280.0, 1620.0));
    set(MaterialIdentifier::BasalticAndesite, makeIgneousRock("Basaltic Andesite", 0x4c4e54U, 0.84, 2820.0, 165.0, 47.0, 1.9, 850.0, 1250.0, 1500.0, -4.55, 6400.0, 565.0));
    set(MaterialIdentifier::Dacite, makeIgneousRock("Dacite", 0x7c7a78U, 0.82, 2650.0, 145.0, 46.0, 2.3, 830.0, 1080.0, 1380.0, -4.55, 8200.0, 535.0));
    set(MaterialIdentifier::Rhyolite, makeIgneousRock("Rhyolite", 0xb8a69aU, 0.80, 2520.0, 135.0, 46.0, 2.5, 820.0, 960.0, 1280.0, -4.55, 9500.0, 515.0));
    set(MaterialIdentifier::Komatiite, makeIgneousRock("Komatiite", 0x424a36U, 0.84, 3150.0, 195.0, 49.0, 3.2, 1150.0, 1420.0, 1880.0, -4.55, 5000.0, 580.0));
    set(MaterialIdentifier::Eclogite, makeRock("Eclogite", MaterialOrigin::Metamorphic, 0x4e664bU, 0.76, 3450.0, 230.0, 51.0, 0.004, 1.0e-11, 3.5, 820.0, 1450.0, 1820.0));

    return catalog;
}

inline constexpr auto kBaseMaterialCatalog = buildBaseCatalog();

} // namespace

MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept {
    const std::size_t baseIndex = static_cast<std::size_t>(extractBaseMaterial(materialIdentifier));
    MaterialProperties properties =
        (baseIndex < kBaseMaterialCatalog.size())
            ? kBaseMaterialCatalog[baseIndex]
            : kBaseMaterialCatalog[static_cast<std::size_t>(MaterialIdentifier::SilicateMagma)];

    if (isMoltenMaterial(materialIdentifier) && extractBaseMaterial(materialIdentifier) != MaterialIdentifier::SilicateMagma) {
        // Molten rock preserves its parent lithology's chemistry and VFT viscosity constants while
        // switching to liquid silicate melt density (~12% melt expansion) and zero yield strength.
        properties.phase = MaterialPhase::Liquid;
        properties.rheologyModel = RheologyModel::VogelFulcherTammannMelt;
        properties.referenceDensityKilogramsPerCubicMeter *= 0.88;
        properties.referenceTemperatureKelvin = std::max(properties.liquidusTemperatureKelvin, 1800.0);
        properties.specificHeatCapacityJoulesPerKilogramKelvin = std::max(properties.specificHeatCapacityJoulesPerKilogramKelvin, 1200.0);
        properties.frictionAngleDegrees = 0.0;
        properties.slidingFrictionCoefficient = 0.0;
        properties.porosityFraction = 0.0;
        properties.hydraulicConductivityMetersPerSecond = 0.0;
        properties.surfaceRoughness = 0.45;
        properties.thermalEmissivity = 0.96;
    }
    return properties;
}

double computeDynamicViscosityPascalSeconds(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    switch (properties.rheologyModel) {
        case RheologyModel::NewtonianFluid: {
            if (extractBaseMaterial(materialIdentifier) == MaterialIdentifier::Water) {
                // Kestin, Sokolov & Wakeham (1978) / Vogel-type liquid water viscosity approximation.
                const double clampedTemperature = std::clamp(temperatureKelvin, 273.15, 600.0);
                return 2.414e-5 * std::pow(10.0, 247.8 / (clampedTemperature - 140.0));
            }
            return std::max(properties.referenceDynamicViscosityPascalSeconds, 1.0e-6);
        }
        case RheologyModel::VogelFulcherTammannMelt: {
            // Giordano, Russell & Dingwell (2008): log10(eta) = A + B / (T - C).
            const double clampedTemperature = std::max(temperatureKelvin, properties.vogelFulcherConstantC + 120.0);
            const double log10Viscosity = std::clamp(
                properties.vogelFulcherConstantA +
                    properties.vogelFulcherConstantB / (clampedTemperature - properties.vogelFulcherConstantC),
                -3.0,
                12.0
            );
            return std::pow(10.0, log10Viscosity);
        }
        case RheologyModel::GranularCoulomb:
            return std::max(properties.referenceDynamicViscosityPascalSeconds, 0.1);
        case RheologyModel::RigidSolid:
            return 1.0e12;
    }
    return 1.0;
}

double computeMaterialDensityKilogramsPerCubicMeter(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    const double temperatureOffset = temperatureKelvin - properties.referenceTemperatureKelvin;
    const double expansionFactor = std::clamp(1.0 - properties.thermalExpansionPerKelvin * temperatureOffset, 0.5, 1.5);
    return properties.referenceDensityKilogramsPerCubicMeter * expansionFactor;
}

double computeCoulombFrictionTangent(MaterialIdentifier materialIdentifier) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    if (properties.rheologyModel != RheologyModel::GranularCoulomb) {
        return 0.0;
    }
    const double angleRadians = std::clamp(properties.frictionAngleDegrees, 0.0, 65.0) * (std::numbers::pi / 180.0);
    return std::tan(angleRadians);
}

} // namespace derivean::simulation::material
