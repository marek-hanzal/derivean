#include "material/fn/MaterialCatalog.hpp"
#include "material/catalog/constant/ReferencePhaseProperties.hpp"
#include "material/catalog/constant/SilicateMeltReferenceViscosities.hpp"
#include "material/catalog/fn/MakeLiquidMaterial.hpp"
#include "material/catalog/fn/MakeMineralRock.hpp"
#include "material/catalog/fn/MakeSilicateRock.hpp"
#include "material/catalog/fn/MakeUnconsolidatedSurfaceMaterial.hpp"

#include <algorithm>
#include <array>

namespace derivean::simulation::material {

namespace {

// -----------------------------------------------------------------------------
// Active GPU-table provenance summary (see BuildGpuMaterialTable.cpp & docs/credits.md):
//   - Density [kg/m^3], specific heat capacity [J/(kg*K)], thermal conductivity [W/(m*K)],
//     friction angle [deg]: Schon (2015) at ~293 K, 101.325 kPa unless noted per family.
//   - Broadband thermal-infrared emissivity [dimensionless]: Salisbury & D'Aria (1992) for rocks,
//     soils, sands, vegetation, and calm liquid water (0.96); Dozier & Warren (1982) and
//     Warren (1984) for pure water ice (0.97) and dry snow (0.985); Solomatov (2000) for
//     molten silicate magma (0.96).
//   - Broadband solar reflectance: linearized Rec.709 luminance of drySurfaceColorHex (calibrated
//     for Water <-> Ice Budyko 1969 ice-albedo contrast and lithology rendering).
//   - Basal drag coefficient [dimensionless]: 0.0025 shallow-water fluid drag; 0.008 granular
//     basal drag (Savage & Hutter 1989).
//   - Silicate melt surface tension [N/m]: 0.36 at 1473-1673 K (Walker & Mullins 1981);
//     catalog metadata only (not read by active GPU shaders).
// -----------------------------------------------------------------------------

constexpr std::array<MaterialProperties, static_cast<std::size_t>(MaterialIdentifier::BaseMaterialCount)>
buildBaseCatalog() noexcept {
    std::array<MaterialProperties, static_cast<std::size_t>(MaterialIdentifier::BaseMaterialCount)> catalog{};
    auto setEntry = [&](MaterialIdentifier identifier, const MaterialProperties& properties) {
        catalog[static_cast<std::size_t>(identifier)] = properties;
    };

    // 0: Air (Dry sea-level standard atmosphere at 288.15 K, 101.325 kPa; ISO 2533 / US Standard Atmosphere 1976).
    MaterialProperties air{};
    air.displayName = "Air";
    air.phase = MaterialPhase::Gas;
    air.origin = MaterialOrigin::Void;
    air.rheologyModel = RheologyModel::NewtonianFluid;
    air.drySurfaceColorHex = 0x87b7e5U;
    air.surfaceRoughness = 0.0;
    air.thermalEmissivity = 0.0;
    air.transparencyFactor = 1.0;
    air.referenceTemperatureKelvin = 288.15;
    air.referenceDensityKilogramsPerCubicMeter = 1.225;
    air.specificHeatCapacityJoulesPerKilogramKelvin = 1005.0;
    air.thermalConductivityWattsPerMeterKelvin = 0.026;
    air.referenceDynamicViscosityPascalSeconds = 1.81e-5;
    setEntry(MaterialIdentifier::Air, air);

    // Organic & unconsolidated surface materials (Schon 2015; Salisbury & D'Aria 1992; Savage & Hutter 1989)
    setEntry(MaterialIdentifier::Moss,
             makeOrganicGranular("Moss", 0x4b6e35U, 0.96, 450.0, 42.0, 2.0, 0.65, 1.0e-4, 0.25, 1800.0, 2.0e-3));
    setEntry(MaterialIdentifier::Soil, makeSilicateGranular("Soil", 0x5c432dU, 0.96, 0.94, 1450.0, 34.0, 5.0, 0.42,
                                                            2.0e-5, 0.60, 1100.0, 1400.0, 1750.0, 2.0e-4));
    setEntry(MaterialIdentifier::Clay, makeSilicateGranular("Clay", 0x8c6d53U, 0.90, 0.94, 1750.0, 24.0, 18.0, 0.45,
                                                            1.0e-8, 0.90, 920.0, 1350.0, 1700.0, 2.0e-6));
    setEntry(MaterialIdentifier::Shale,
             makeSilicateCrustalRock("Shale", MaterialOrigin::Sedimentary, 0x50545aU, 0.88, 0.94, 2450.0, 45.0, 32.0,
                                     0.06, 1.0e-11, 1.6, 860.0, 1300.0, 1650.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Chalk, makeCarbonateRock("Chalk", MaterialOrigin::Sedimentary, 0xd8d5c8U, 0.94, 2100.0,
                                                          25.0, 34.0, 0.30, 1.0e-6, 1.2, 850.0, 1500.0, 1800.0));
    setEntry(MaterialIdentifier::Basalt,
             makeSilicateIgneousRock("Basalt", 0x3b3d42U, 0.84, 0.95, 2950.0, 180.0, 48.0, 1.8, 860.0, 1320.0, 1520.0,
                                     maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::Timber, makeNonMeltingOrganicSolid("Timber", 0x735135U, 0.90, 0.90, 650.0, 45.0, 35.0,
                                                                    0.45, 1.0e-7, 0.14, 1700.0));
    setEntry(MaterialIdentifier::Leaf,
             makeOrganicGranular("Leaf", 0x3d6b2eU, 0.94, 280.0, 36.0, 0.5, 0.70, 5.0e-4, 0.15, 2200.0, 1.0e-2));
    // Bedrock: generic mafic lower-crustal basement (Basalt GRD08 dry VFT melt proxy).
    setEntry(MaterialIdentifier::Bedrock,
             makeSilicateIgneousRock("Bedrock", 0x2c2f36U, 0.86, 0.94, 3050.0, 240.0, 52.0, 3.0, 820.0, 1400.0, 1950.0,
                                     maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::Sand, makeSilicateGranular("Sand", 0xc3a478U, 0.98, 0.92, 1600.0, 33.0, 0.0, 0.35,
                                                            1.0e-4, 0.30, 830.0, 1450.0, 1900.0, 5.0e-4));
    // 11: Liquid Water at 293.15 K, 101.325 kPa (Wagner & Pruss 2002 IAPWS-95 rho=998 kg/m^3, c_p=4182 J/(kg*K);
    // Feistel 2003 L_f=333.5 kJ/kg near triple point; Kestin et al. 1978 eta=1.002e-3 Pa*s;
    // Vargaftik et al. 1983 sigma=0.0728 N/m at 293.15 K; Salisbury & D'Aria 1992 emissivity 0.96).
    // Visible-light refractive index 1.333 from Pharr, Jakob & Humphreys (2018), section 8.2.
    setEntry(MaterialIdentifier::Water,
             makeLiquid("Water", RheologyModel::NewtonianFluid, 0x2f939bU, 0.12, 0.96, 0.78, 998.0, 293.15, 0.598,
                        4182.0, 273.15, 273.15, pureWaterIceLatentHeatFusionJoulesPerKilogram, 1.002e-3, 0.0728,
                        SilicateMeltVogelFulcherParameters{0.0, 0.0, 0.0}, 1.333));

    // Igneous & metamorphic core rocks
    setEntry(MaterialIdentifier::Granite,
             makeSilicateIgneousRock("Granite", 0x9b948bU, 0.80, 0.92, 2680.0, 160.0, 48.0, 2.9, 790.0, 980.0, 1320.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Gneiss,
             makeSilicateCrustalRock("Gneiss", MaterialOrigin::Metamorphic, 0x767470U, 0.82, 0.92, 2750.0, 175.0, 47.0,
                                     0.008, 1.0e-10, 2.8, 800.0, 1020.0, 1380.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Schist,
             makeSilicateCrustalRock("Schist", MaterialOrigin::Metamorphic, 0x62666bU, 0.84, 0.93, 2700.0, 95.0, 38.0,
                                     0.02, 1.0e-9, 2.4, 820.0, 1050.0, 1420.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherDaciteDry));
    // Quartzite: high-SiO2 metamorphic rock mapped to anhydrous Rhyolite end-member VFT (pure SiO2 lies outside GRD08
    // Al2O3/alkali range).
    setEntry(MaterialIdentifier::Quartzite,
             makeSilicateCrustalRock("Quartzite", MaterialOrigin::Metamorphic, 0xc7c2b8U, 0.76, 0.91, 2650.0, 240.0,
                                     52.0, 0.005, 1.0e-11, 5.2, 740.0, 1600.0, 1980.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Marble,
             makeCarbonateRock("Marble", MaterialOrigin::Metamorphic, 0xe3dfd6U, 0.65, 2710.0, 110.0, 44.0, 0.01,
                               1.0e-10, 2.7, 860.0, 1500.0, 1780.0));
    setEntry(MaterialIdentifier::Andesite,
             makeSilicateIgneousRock("Andesite", 0x5c5e63U, 0.83, 0.94, 2740.0, 155.0, 46.0, 2.1, 840.0, 1180.0, 1460.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Tuff,
             makeSilicateCrustalRock("Tuff", MaterialOrigin::Igneous, 0x8e8373U, 0.94, 0.94, 1850.0, 30.0, 36.0, 0.28,
                                     1.0e-6, 1.0, 880.0, 1150.0, 1450.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Peridotite,
             makeSilicateIgneousRock("Peridotite", 0x4f5a34U, 0.82, 0.94, 3300.0, 200.0, 50.0, 4.0, 1200.0, 1400.0,
                                     2000.0, maficSilicateLatentHeatFusionJoulesPerKilogram,
                                     vogelFulcherPeridotiteDry));

    // Sedimentary rocks
    setEntry(MaterialIdentifier::Sandstone,
             makeSilicateCrustalRock("Sandstone", MaterialOrigin::Sedimentary, 0xb89a6eU, 0.90, 0.92, 2320.0, 75.0,
                                     40.0, 0.16, 1.0e-5, 2.3, 830.0, 1450.0, 1880.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Conglomerate,
             makeSilicateCrustalRock("Conglomerate", MaterialOrigin::Sedimentary, 0x8f7c66U, 0.92, 0.93, 2380.0, 65.0,
                                     42.0, 0.14, 2.0e-5, 2.0, 840.0, 1420.0, 1820.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Mudstone,
             makeSilicateCrustalRock("Mudstone", MaterialOrigin::Sedimentary, 0x6b6054U, 0.90, 0.94, 2350.0, 38.0, 30.0,
                                     0.10, 1.0e-10, 1.5, 880.0, 1320.0, 1680.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Limestone,
             makeCarbonateRock("Limestone", MaterialOrigin::Sedimentary, 0xc4beaeU, 0.84, 2560.0, 95.0, 42.0, 0.08,
                               1.0e-7, 2.2, 840.0, 1500.0, 1820.0));
    setEntry(MaterialIdentifier::RockSalt, makeEvaporiteSaltRock());
    setEntry(MaterialIdentifier::Coal,
             makeNonMeltingOrganicSolid("Coal", 0x222326U, 0.72, 0.95, 1380.0, 22.0, 32.0, 0.06, 1.0e-8, 0.28, 1260.0));

    // Granular regolith, sediments, snow & ice
    setEntry(MaterialIdentifier::Scree, makeSilicateGranular("Scree", 0x6c6a66U, 0.95, 0.94, 1750.0, 37.0, 0.0, 0.38,
                                                             1.0e-2, 0.80, 830.0, 1350.0, 1750.0, 5.0e-2));
    setEntry(MaterialIdentifier::Gravel, makeSilicateGranular("Gravel", 0x807c75U, 0.95, 0.94, 1720.0, 36.0, 0.0, 0.34,
                                                              5.0e-3, 0.70, 830.0, 1380.0, 1780.0, 1.0e-2));
    setEntry(MaterialIdentifier::Silt, makeSilicateGranular("Silt", 0x9c8b75U, 0.95, 0.94, 1550.0, 29.0, 2.0, 0.42,
                                                            5.0e-6, 0.50, 860.0, 1400.0, 1800.0, 3.0e-5));
    setEntry(MaterialIdentifier::Till, makeSilicateGranular("Glacial Till", 0x7a756cU, 0.94, 0.94, 1850.0, 35.0, 8.0,
                                                            0.28, 1.0e-6, 1.00, 850.0, 1380.0, 1780.0, 2.0e-3));
    setEntry(MaterialIdentifier::Regolith, makeSilicateGranular("Regolith", 0x736c63U, 0.96, 0.94, 1650.0, 35.0, 1.5,
                                                                0.38, 5.0e-5, 0.45, 840.0, 1350.0, 1750.0, 1.0e-3));
    setEntry(MaterialIdentifier::Snow, makeDrySnow());
    setEntry(MaterialIdentifier::Ice, makeWaterIce());

    // Generic primitive silicate magma ocean (Solomatov 2000; Lebrun et al. 2013; GRD08 dry pyrolite VFT)
    setEntry(MaterialIdentifier::SilicateMagma,
             makeLiquid("Silicate Magma", RheologyModel::VogelFulcherTammannMelt, 0xff6a1aU, 0.50, 0.96, 0.0, 2900.0,
                        2200.0, 1.5, 1200.0, 1400.0, 1750.0, maficSilicateLatentHeatFusionJoulesPerKilogram, 0.05,
                        silicateMeltSurfaceTensionNewtonsPerMeter, vogelFulcherPeridotiteDry));
    // Kimberlite: uses anhydrous ultramafic Komatiite GRD08 proxy (volatile CO2-rich kimberlite melts lie outside
    // GRD08).
    setEntry(MaterialIdentifier::Kimberlite,
             makeSilicateIgneousRock("Kimberlite", 0x3f474dU, 0.86, 0.94, 2880.0, 140.0, 45.0, 2.4, 880.0, 1320.0,
                                     1680.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherKomatiiteDry));
    setEntry(MaterialIdentifier::IronFormation,
             makeFerrousOreRock("Iron Formation", MaterialOrigin::Sedimentary, 0x6b2f26U, 0.78, 3600.0, 210.0, 48.0,
                                1.0e-10, 4.5, 680.0, 1500.0, 1810.0));
    setEntry(MaterialIdentifier::OreVein, makeFerrousOreRock("Ore Vein", MaterialOrigin::Metamorphic, 0x8f7742U, 0.60,
                                                             4100.0, 145.0, 46.0, 1.0e-9, 5.0, 620.0, 1350.0, 1680.0));
    // Silica Sinter: high-SiO2 hydrothermal silica deposit mapped to anhydrous Rhyolite VFT proxy.
    setEntry(MaterialIdentifier::Sinter,
             makeSilicateCrustalRock("Silica Sinter", MaterialOrigin::Sedimentary, 0xd9d2c5U, 0.88, 0.91, 1950.0, 35.0,
                                     38.0, 0.25, 1.0e-5, 1.1, 840.0, 1550.0, 1900.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Travertine,
             makeCarbonateRock("Travertine", MaterialOrigin::Sedimentary, 0xd4c3a3U, 0.85, 2250.0, 55.0, 40.0, 0.18,
                               2.0e-5, 1.7, 850.0, 1500.0, 1800.0));
    setEntry(MaterialIdentifier::Ignimbrite,
             makeSilicateIgneousRock("Ignimbrite", 0x998b7cU, 0.90, 0.92, 2150.0, 65.0, 41.0, 1.4, 860.0, 1080.0,
                                     1380.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Hyaloclastite,
             makeSilicateIgneousRock("Hyaloclastite", 0x4a433dU, 0.92, 0.95, 2200.0, 42.0, 38.0, 1.2, 880.0, 1300.0,
                                     1520.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::PillowLava,
             makeSilicateIgneousRock("Pillow Lava", 0x33363bU, 0.80, 0.95, 2900.0, 165.0, 46.0, 1.8, 860.0, 1320.0,
                                     1520.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::LapilliTuff,
             makeSilicateCrustalRock("Lapilli Tuff", MaterialOrigin::Igneous, 0x786e64U, 0.95, 0.94, 1750.0, 24.0, 36.0,
                                     0.32, 5.0e-5, 0.9, 880.0, 1180.0, 1480.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::VolcanicAsh,
             makeSilicateGranular("Volcanic Ash", 0x6b6966U, 0.97, 0.94, 1100.0, 34.0, 1.0, 0.52, 2.0e-5, 0.35, 860.0,
                                  1150.0, 1450.0, 1.0e-4));
    setEntry(MaterialIdentifier::BakedEarth,
             makeSilicateCrustalRock("Baked Earth", MaterialOrigin::Metamorphic, 0x8f4c35U, 0.92, 0.94, 1900.0, 32.0,
                                     38.0, 0.20, 1.0e-6, 1.1, 880.0, 1350.0, 1700.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Hornfels,
             makeSilicateCrustalRock("Hornfels", MaterialOrigin::Metamorphic, 0x454347U, 0.78, 0.94, 2800.0, 210.0,
                                     50.0, 0.008, 1.0e-11, 2.6, 820.0, 1280.0, 1620.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasalticAndesiteDry));
    setEntry(MaterialIdentifier::BasalticAndesite,
             makeSilicateIgneousRock("Basaltic Andesite", 0x4c4e54U, 0.84, 0.94, 2820.0, 165.0, 47.0, 1.9, 850.0,
                                     1250.0, 1500.0, maficSilicateLatentHeatFusionJoulesPerKilogram,
                                     vogelFulcherBasalticAndesiteDry));
    setEntry(MaterialIdentifier::Dacite,
             makeSilicateIgneousRock("Dacite", 0x7c7a78U, 0.82, 0.93, 2650.0, 145.0, 46.0, 2.3, 830.0, 1080.0, 1380.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherDaciteDry));
    setEntry(MaterialIdentifier::Rhyolite,
             makeSilicateIgneousRock("Rhyolite", 0xb8a69aU, 0.80, 0.92, 2520.0, 135.0, 46.0, 2.5, 820.0, 960.0, 1280.0,
                                     felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Komatiite,
             makeSilicateIgneousRock("Komatiite", 0x424a36U, 0.84, 0.94, 3150.0, 195.0, 49.0, 3.2, 1150.0, 1420.0,
                                     1880.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherKomatiiteDry));
    // Eclogite: high-pressure basaltic protolith mapped to anhydrous MORB Basalt GRD08 VFT melt.
    setEntry(MaterialIdentifier::Eclogite,
             makeSilicateCrustalRock("Eclogite", MaterialOrigin::Metamorphic, 0x4e664bU, 0.76, 0.94, 3450.0, 230.0,
                                     51.0, 0.004, 1.0e-11, 3.5, 820.0, 1450.0, 1820.0,
                                     maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));

    return catalog;
}

inline constexpr auto baseMaterialCatalog = buildBaseCatalog();

} // namespace

MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept {
    const MaterialIdentifier baseMaterial = extractBaseMaterial(materialIdentifier);
    const std::size_t baseIndex = static_cast<std::size_t>(baseMaterial);
    MaterialProperties properties =
        (baseIndex < baseMaterialCatalog.size())
            ? baseMaterialCatalog[baseIndex]
            : baseMaterialCatalog[static_cast<std::size_t>(MaterialIdentifier::SilicateMagma)];

    if (isMoltenMaterial(materialIdentifier) && baseMaterial != MaterialIdentifier::SilicateMagma) {
        if (baseMaterial == MaterialIdentifier::Ice || baseMaterial == MaterialIdentifier::Water) {
            return baseMaterialCatalog[static_cast<std::size_t>(MaterialIdentifier::Water)];
        }
        // Molten rock preserves its parent lithology's chemistry and rheology family (VFT for
        // silicate melts, Newtonian for ionic/metallic melts such as halite, carbonate, and ore)
        // while switching to liquid melt density (~12% silicate melt expansion) and zero yield strength.
        properties.phase = MaterialPhase::Liquid;
        const bool hasSilicateVogelFulcherModel = (properties.vogelFulcherConstantB > 0.0);
        properties.rheologyModel =
            hasSilicateVogelFulcherModel ? RheologyModel::VogelFulcherTammannMelt : RheologyModel::NewtonianFluid;
        properties.referenceDensityKilogramsPerCubicMeter *= 0.88;
        properties.referenceTemperatureKelvin = std::max(properties.liquidusTemperatureKelvin, 1800.0);
        if (hasSilicateVogelFulcherModel) {
            properties.specificHeatCapacityJoulesPerKilogramKelvin =
                std::max(properties.specificHeatCapacityJoulesPerKilogramKelvin, 1200.0);
            properties.thermalEmissivity = 0.96;
        }
        properties.frictionAngleDegrees = 0.0;
        properties.slidingFrictionCoefficient = 0.0;
        properties.porosityFraction = 0.0;
        properties.hydraulicConductivityMetersPerSecond = 0.0;
        properties.surfaceRoughness = 0.45;
    }
    return properties;
}

} // namespace derivean::simulation::material
