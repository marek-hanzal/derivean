// Cohesive 51-material planetary petrology, hydrology, cryosphere, granular, and rheology catalog with explicit source traceability (750 lines).
#include "material/fn/MaterialCatalog.hpp"

#include "material/fn/LiquidWaterViscosity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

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

// Pure H2O Ice Ih <-> Liquid Water specific enthalpy of fusion [J/kg]:
// Feistel (2003, Prog. Oceanogr. 58, p. 83 / PDF p. 41) reports ~333.5 kJ/kg near the triple point
// (273.16 K, 611.657 Pa). Feistel & Wagner (2006, IAPWS-06 / TEOS-10) refine this to 333,445 J/kg at
// the triple point and 333,426.5 J/kg at normal pressure (273.15 K, 101.325 kPa), within 0.022%.
inline constexpr double pureWaterIceLatentHeatFusionJoulesPerKilogram = 333500.0;

// Silicate fusion enthalpy reference families [J/kg] at 101.325 kPa:
// - Mafic/ultramafic silicates: 400 kJ/kg (Solomatov 2000; Lebrun et al. 2013; Turcotte & Schubert 2014).
// - Intermediate/felsic crustal silicates: 350 kJ/kg (Kojitani & Akaogi 1997; Turcotte & Schubert 2014).
inline constexpr double maficSilicateLatentHeatFusionJoulesPerKilogram = 4.0e5;
inline constexpr double felsicSilicateLatentHeatFusionJoulesPerKilogram = 3.5e5;

// Molten silicate surface tension [N/m] at 1473-1673 K (Walker & Mullins 1981).
inline constexpr double silicateMeltSurfaceTensionNewtonsPerMeter = 0.36;

// Reproducible Giordano, Russell & Dingwell (2008, EPSL 271, Table 1) VFT melt viscosity model:
//   log10(eta [Pa*s]) = A + B / (T [K] - C), universal high-T limit A = -4.55 (+/- 0.21).
// All B and C pairs below are evaluated directly from Table 1 (mol% oxides, anhydrous 0 wt% H2O,
// 0 wt% F2O-1; molecular weights SiO2=60.0843, TiO2=79.8658, Al2O3=101.9613, FeO=71.8444,
// MnO=70.9374, MgO=40.3044, CaO=56.0774, Na2O=61.9789, K2O=94.1960, P2O5=141.9445 g/mol).
// Valid liquid-melt temperature range: T > C + 120 K through ~2600 K (0.1 MPa).
struct SilicateMeltVogelFulcherParameters {
    double constantA; // log10(Pa*s)
    double constantB; // K
    double constantC; // K
};

// Anhydrous Pyrolite / Peridotite (McDonough & Sun 1995, Table 3, wt%:
// SiO2 45.00, TiO2 0.20, Al2O3 4.45, FeO 8.05, MnO 0.135, MgO 37.80, CaO 3.55, Na2O 0.36, K2O 0.029, P2O5 0.021).
// Note: MgO=37.8 wt% exceeds GRD08 natural-volcanic calibration (~25-30 wt% MgO); high-MgO extrapolation
// yields eta(2000 K) = 0.068 Pa*s and eta(2400 K) = 0.012 Pa*s, consistent with Solomatov (2000).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherPeridotiteDry{-4.55, 4614.2, 636.4};

// Anhydrous Al-undepleted Munro Komatiite (Arndt 2008, wt%:
// SiO2 46.50, TiO2 0.35, Al2O3 7.50, FeO 11.20, MnO 0.18, MgO 26.50, CaO 7.20, Na2O 0.45, K2O 0.05, P2O5 0.03).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherKomatiiteDry{-4.55, 4531.4, 635.7};

// Anhydrous All-MORB Mean Basalt (Gale et al. 2013, Table 2, wt%:
// SiO2 50.47, TiO2 1.68, Al2O3 14.70, FeO 10.43, MnO 0.18, MgO 7.58, CaO 11.39, Na2O 2.79, K2O 0.16, P2O5 0.18).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherBasaltDry{-4.55, 5422.8, 614.8};

// Anhydrous Average Basaltic Andesite (Le Maitre 1976, wt%:
// SiO2 54.50, TiO2 1.05, Al2O3 16.50, FeO 8.40, MnO 0.15, MgO 5.20, CaO 8.40, Na2O 3.30, K2O 1.20, P2O5 0.20).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherBasalticAndesiteDry{-4.55, 6401.2, 564.3};

// Anhydrous Average Andesite (Le Maitre 1976, Table 4, wt%:
// SiO2 58.86, TiO2 0.88, Al2O3 17.22, FeO 6.80, MnO 0.15, MgO 3.53, CaO 6.92, Na2O 3.54, K2O 1.82, P2O5 0.28).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherAndesiteDry{-4.55, 7358.1, 522.2};

// Anhydrous Average Dacite (Le Maitre 1976, wt%:
// SiO2 65.80, TiO2 0.58, Al2O3 15.90, FeO 4.50, MnO 0.11, MgO 1.80, CaO 4.60, Na2O 4.10, K2O 2.40, P2O5 0.17).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherDaciteDry{-4.55, 9003.6, 441.2};

// Anhydrous Average Granite (Le Maitre 1976, Table 4, wt%:
// SiO2 72.04, TiO2 0.30, Al2O3 14.42, FeO 2.76, MnO 0.05, MgO 0.71, CaO 1.82, Na2O 3.69, K2O 4.12, P2O5 0.12).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherGraniteDry{-4.55, 10608.5, 362.4};

// Anhydrous Average Rhyolite (Le Maitre 1976, Table 4, wt%:
// SiO2 73.60, TiO2 0.28, Al2O3 13.45, FeO 2.02, MnO 0.06, MgO 0.38, CaO 1.15, Na2O 3.58, K2O 4.50, P2O5 0.07).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherRhyoliteDry{-4.55, 11169.2, 335.6};

// Silicate igneous rock family (Schon 2015 petrophysics at ~290 K, 101.325 kPa; Salisbury & D'Aria 1992
// TIR emissivity; Giordano et al. 2008 Table 1 VFT melt parameters; Walker & Mullins 1981 melt tension).
constexpr MaterialProperties makeSilicateIgneousRock(
    std::string_view displayName,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Igneous;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 3.0e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.78;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-9;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = latentHeatFusionJoulesPerKilogram;
    properties.vogelFulcherConstantA = vogelFulcherParameters.constantA;
    properties.vogelFulcherConstantB = vogelFulcherParameters.constantB;
    properties.vogelFulcherConstantC = vogelFulcherParameters.constantC;
    properties.surfaceTensionNewtonsPerMeter = silicateMeltSurfaceTensionNewtonsPerMeter;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Silicate sedimentary, metamorphic, and pyroclastic crustal rocks with explicit VFT melt family proxy
// and explicit emissivity/fusion enthalpy (never silently inheriting a single default rock template).
constexpr MaterialProperties makeSilicateCrustalRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters
) noexcept {
    MaterialProperties properties = makeSilicateIgneousRock(
        displayName,
        surfaceColorHex,
        surfaceRoughness,
        thermalEmissivity,
        densityKilogramsPerCubicMeter,
        compressiveStrengthMegapascals,
        frictionAngleDegrees,
        thermalConductivityWattsPerMeterKelvin,
        specificHeatCapacityJoulesPerKilogramKelvin,
        solidusTemperatureKelvin,
        liquidusTemperatureKelvin,
        latentHeatFusionJoulesPerKilogram,
        vogelFulcherParameters
    );
    properties.origin = origin;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    return properties;
}

// Carbonate rock family (CaCO3: Chalk, Limestone, Marble, Travertine).
// At 101.325 kPa CaCO3 thermally decarbonates (~1170 K); high-pressure congruent calcite fusion
// (~1500-1800 K, L_f ~ 360 kJ/kg, Irving & Wyllie 1975) produces an ionic low-viscosity Newtonian
// carbonate liquid (~0.02 Pa*s, Dobson et al. 1996) rather than a polymerized silicate VFT melt.
// Broadband TIR emissivity 0.94 (Salisbury & D'Aria 1992).
constexpr MaterialProperties makeCarbonateRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = origin;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.94;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.5e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.72;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 3.6e5;
    properties.referenceDynamicViscosityPascalSeconds = 0.02;
    properties.surfaceTensionNewtonsPerMeter = 0.21;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Evaporite halite (NaCl) rock (Chase 1998 NIST-JANAF: T_fus = 1074 K, L_f = 481.8 kJ/kg;
// Janz 1988: molten ionic NaCl Newtonian viscosity ~1.0e-3 Pa*s, surface tension 0.114 N/m at 1074 K;
// Salisbury & D'Aria 1992: impure polycrystalline rock salt broadband TIR emissivity ~0.85).
constexpr MaterialProperties makeEvaporiteSaltRock() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Rock Salt";
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Sedimentary;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = 0xebe6dfU;
    properties.surfaceRoughness = 0.62;
    properties.thermalEmissivity = 0.85;
    properties.referenceDensityKilogramsPerCubicMeter = 2160.0;
    properties.thermalExpansionPerKelvin = 1.2e-4;
    properties.compressiveStrengthMegapascals = 28.0;
    properties.cohesionKilopascals = 28.0 * 180.0;
    properties.frictionAngleDegrees = 34.0;
    properties.slidingFrictionCoefficient = 0.65;
    properties.loadCapacityKilograms = 28.0 * 1.6;
    properties.stableSlopeDegrees = 46.0;
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-12;
    properties.referenceTemperatureKelvin = 293.15;
    properties.thermalConductivityWattsPerMeterKelvin = 5.5;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 860.0;
    properties.solidusTemperatureKelvin = 1074.0;
    properties.liquidusTemperatureKelvin = 1080.0;
    properties.latentHeatFusionJoulesPerKilogram = 481800.0;
    properties.referenceDynamicViscosityPascalSeconds = 1.0e-3;
    properties.surfaceTensionNewtonsPerMeter = 0.114;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Ferrous oxide / metallic ore-bearing rocks (IronFormation, OreVein).
// Calibrated family estimate grounded in metallic iron / oxide fusion (Chase 1998: Fe L_f = 247 kJ/kg;
// BIF oxide-chert mixture ~270 kJ/kg), low-viscosity Newtonian liquid melt (~0.01 Pa*s), and
// iron-oxide-bearing rock broadband TIR emissivity ~0.88 (Salisbury & D'Aria 1992).
constexpr MaterialProperties makeFerrousOreRock(
    std::string_view displayName,
    MaterialOrigin origin,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = origin;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.88;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 3.0e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.75;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = 0.02;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 290.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = 2.7e5;
    properties.referenceDynamicViscosityPascalSeconds = 0.01;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Non-melting organic solids (Timber, Coal): pyrolyze rather than melting reversibly, so
// solidus = liquidus = latentHeatFusion = 0 and all silicate VFT / melt-tension fields stay 0.
constexpr MaterialProperties makeNonMeltingOrganicSolid(
    std::string_view displayName,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double compressiveStrengthMegapascals,
    double frictionAngleDegrees,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Organic;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 1.5e-5;
    properties.compressiveStrengthMegapascals = compressiveStrengthMegapascals;
    properties.cohesionKilopascals = compressiveStrengthMegapascals * 180.0;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.65;
    properties.loadCapacityKilograms = compressiveStrengthMegapascals * 1.6;
    properties.stableSlopeDegrees = std::min(75.0, frictionAngleDegrees + 12.0);
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 293.15;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Pure H2O Ice Ih at 273.15 K, 101.325 kPa:
// - Density 917 kg/m^3, specific heat 2097 J/(kg*K), k = 2.22 W/(m*K) (Feistel & Wagner 2006, IAPWS-06).
// - Fusion enthalpy 333,500 J/kg (Feistel 2003, p. 83 / PDF p. 41; identical to Water parent slot).
// - Broadband TIR emissivity 0.97 (Dozier & Warren 1982; Warren 1984).
// - Thermodynamic parent in PhaseEquilibrium / GPU shaders resolves Ice <-> Water to Water (slot 11)
//   so equal column mass conserves identical L_f = 333,500 J/kg across freezing and melting.
constexpr MaterialProperties makeWaterIce() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Ice";
    properties.phase = MaterialPhase::Solid;
    properties.origin = MaterialOrigin::Fluid;
    properties.rheologyModel = RheologyModel::RigidSolid;
    properties.drySurfaceColorHex = 0xbfe3f2U;
    properties.surfaceRoughness = 0.22;
    properties.thermalEmissivity = 0.97;
    properties.transparencyFactor = 0.42;
    properties.referenceDensityKilogramsPerCubicMeter = 917.0;
    properties.thermalExpansionPerKelvin = 1.6e-4;
    properties.compressiveStrengthMegapascals = 8.0;
    properties.cohesionKilopascals = 8.0 * 180.0;
    properties.frictionAngleDegrees = 26.0;
    properties.slidingFrictionCoefficient = 0.10;
    properties.loadCapacityKilograms = 8.0 * 1.6;
    properties.stableSlopeDegrees = 38.0;
    properties.porosityFraction = 0.01;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-11;
    properties.referenceTemperatureKelvin = 273.15;
    properties.thermalConductivityWattsPerMeterKelvin = 2.22;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 2097.0;
    properties.solidusTemperatureKelvin = 273.15;
    properties.liquidusTemperatureKelvin = 273.15;
    properties.latentHeatFusionJoulesPerKilogram = pureWaterIceLatentHeatFusionJoulesPerKilogram;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

// Seasonal settled dry snowpack at 268.15 K (-5 C), 101.325 kPa (Cuffey & Paterson 2010;
// Dozier & Warren 1982; Feistel 2003):
// - Bulk density 350 kg/m^3, porosity 0.60 (~38% solid ice volume + ~62% pore air).
// - Broadband TIR emissivity 0.985 (Dozier & Warren 1982).
// - Specific latent heat of fusion 333,500 J/kg is defined PER KILOGRAM OF SOLID ICE MASS
//   (dry snow skeleton): interstitial air represents only ~0.22% of bulk mass at 350 kg/m^3, so
//   melting 1 kg of dry snow consumes the pure-ice fusion enthalpy within 0.2%. For wet snow-water
//   mixtures with liquid mass fraction w_liquid, effective fusion enthalpy scales as (1 - w_liquid) * L_f.
//   Note: GranularCoulomb entries currently execute granular arrest without GPU melt transition.
constexpr MaterialProperties makeDrySnow() noexcept {
    MaterialProperties properties{};
    properties.displayName = "Snow";
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Unconsolidated;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = 0xf4f7faU;
    properties.surfaceRoughness = 0.95;
    properties.thermalEmissivity = 0.985;
    properties.referenceDensityKilogramsPerCubicMeter = 350.0;
    properties.thermalExpansionPerKelvin = 1.6e-4;
    properties.cohesionKilopascals = 1.0;
    properties.frictionAngleDegrees = 38.0;
    properties.slidingFrictionCoefficient = 0.30;
    properties.loadCapacityKilograms = 6.0;
    properties.stableSlopeDegrees = 38.0;
    properties.porosityFraction = 0.60;
    properties.hydraulicConductivityMetersPerSecond = 1.0e-4;
    properties.referenceTemperatureKelvin = 268.15;
    properties.thermalConductivityWattsPerMeterKelvin = 0.25;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = 2090.0;
    properties.solidusTemperatureKelvin = 273.15;
    properties.liquidusTemperatureKelvin = 273.15;
    properties.latentHeatFusionJoulesPerKilogram = pureWaterIceLatentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = 1.0e-3;
    return properties;
}

// Unconsolidated mineral silicate sediments and regolith (Schon 2015; Savage & Hutter 1989;
// Salisbury & D'Aria 1992 broadband TIR emissivity). VFT melt parameters remain 0 because
// GranularCoulomb rheology does not execute VFT melt flow or GPU phase transition.
constexpr MaterialProperties makeSilicateGranular(
    std::string_view displayName,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double densityKilogramsPerCubicMeter,
    double frictionAngleDegrees,
    double cohesionKilopascals,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double grainSizeMeters
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Unconsolidated;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.0e-5;
    properties.cohesionKilopascals = cohesionKilopascals;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.62;
    properties.loadCapacityKilograms = std::max(6.0, densityKilogramsPerCubicMeter * 0.015);
    properties.stableSlopeDegrees = frictionAngleDegrees;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 285.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    // Reference quartz-feldspar silicate grain fusion enthalpy (inactive while GranularCoulomb).
    properties.latentHeatFusionJoulesPerKilogram = felsicSilicateLatentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = grainSizeMeters;
    return properties;
}

// Non-melting organic granular litter/bryophytes (Moss, Leaf; Salisbury & D'Aria 1992 emissivity 0.96).
constexpr MaterialProperties makeOrganicGranular(
    std::string_view displayName,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double densityKilogramsPerCubicMeter,
    double frictionAngleDegrees,
    double cohesionKilopascals,
    double porosityFraction,
    double hydraulicConductivityMetersPerSecond,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double grainSizeMeters
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Granular;
    properties.origin = MaterialOrigin::Organic;
    properties.rheologyModel = RheologyModel::GranularCoulomb;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = 0.96;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = 2.0e-5;
    properties.cohesionKilopascals = cohesionKilopascals;
    properties.frictionAngleDegrees = frictionAngleDegrees;
    properties.slidingFrictionCoefficient = 0.62;
    properties.loadCapacityKilograms = std::max(6.0, densityKilogramsPerCubicMeter * 0.015);
    properties.stableSlopeDegrees = frictionAngleDegrees;
    properties.porosityFraction = porosityFraction;
    properties.hydraulicConductivityMetersPerSecond = hydraulicConductivityMetersPerSecond;
    properties.referenceTemperatureKelvin = 285.0;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.referenceDynamicViscosityPascalSeconds = 0.5;
    properties.basalDragCoefficient = 0.008;
    properties.grainSizeMeters = grainSizeMeters;
    return properties;
}

constexpr MaterialProperties makeLiquid(
    std::string_view displayName,
    RheologyModel rheologyModel,
    std::uint32_t surfaceColorHex,
    double surfaceRoughness,
    double thermalEmissivity,
    double transparencyFactor,
    double densityKilogramsPerCubicMeter,
    double referenceTemperatureKelvin,
    double thermalConductivityWattsPerMeterKelvin,
    double specificHeatCapacityJoulesPerKilogramKelvin,
    double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin,
    double latentHeatFusionJoulesPerKilogram,
    double referenceDynamicViscosityPascalSeconds,
    double surfaceTensionNewtonsPerMeter,
    SilicateMeltVogelFulcherParameters vogelFulcherParameters,
    double refractiveIndexRelativeToAir = MaterialProperties{}.refractiveIndexRelativeToAir
) noexcept {
    MaterialProperties properties{};
    properties.displayName = displayName;
    properties.phase = MaterialPhase::Liquid;
    properties.origin = MaterialOrigin::Fluid;
    properties.rheologyModel = rheologyModel;
    properties.drySurfaceColorHex = surfaceColorHex;
    properties.surfaceRoughness = surfaceRoughness;
    properties.thermalEmissivity = thermalEmissivity;
    properties.transparencyFactor = transparencyFactor;
    properties.refractiveIndexRelativeToAir = refractiveIndexRelativeToAir;
    properties.referenceDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter;
    properties.thermalExpansionPerKelvin = (rheologyModel == RheologyModel::NewtonianFluid) ? 2.1e-4 : 3.0e-5;
    properties.frictionAngleDegrees = 0.0;
    properties.slidingFrictionCoefficient = 0.0;
    properties.referenceTemperatureKelvin = referenceTemperatureKelvin;
    properties.thermalConductivityWattsPerMeterKelvin = thermalConductivityWattsPerMeterKelvin;
    properties.specificHeatCapacityJoulesPerKilogramKelvin = specificHeatCapacityJoulesPerKilogramKelvin;
    properties.solidusTemperatureKelvin = solidusTemperatureKelvin;
    properties.liquidusTemperatureKelvin = liquidusTemperatureKelvin;
    properties.latentHeatFusionJoulesPerKilogram = latentHeatFusionJoulesPerKilogram;
    properties.referenceDynamicViscosityPascalSeconds = referenceDynamicViscosityPascalSeconds;
    properties.vogelFulcherConstantA = vogelFulcherParameters.constantA;
    properties.vogelFulcherConstantB = vogelFulcherParameters.constantB;
    properties.vogelFulcherConstantC = vogelFulcherParameters.constantC;
    properties.surfaceTensionNewtonsPerMeter = surfaceTensionNewtonsPerMeter;
    properties.basalDragCoefficient = 0.0025;
    return properties;
}

constexpr std::array<MaterialProperties, static_cast<std::size_t>(MaterialIdentifier::BaseMaterialCount)> buildBaseCatalog() noexcept {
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
    setEntry(MaterialIdentifier::Moss, makeOrganicGranular("Moss", 0x4b6e35U, 0.96, 450.0, 42.0, 2.0, 0.65, 1.0e-4, 0.25, 1800.0, 2.0e-3));
    setEntry(MaterialIdentifier::Soil, makeSilicateGranular("Soil", 0x5c432dU, 0.96, 0.94, 1450.0, 34.0, 5.0, 0.42, 2.0e-5, 0.60, 1100.0, 1400.0, 1750.0, 2.0e-4));
    setEntry(MaterialIdentifier::Clay, makeSilicateGranular("Clay", 0x8c6d53U, 0.90, 0.94, 1750.0, 24.0, 18.0, 0.45, 1.0e-8, 0.90, 920.0, 1350.0, 1700.0, 2.0e-6));
    setEntry(MaterialIdentifier::Shale, makeSilicateCrustalRock("Shale", MaterialOrigin::Sedimentary, 0x50545aU, 0.88, 0.94, 2450.0, 45.0, 32.0, 0.06, 1.0e-11, 1.6, 860.0, 1300.0, 1650.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Chalk, makeCarbonateRock("Chalk", MaterialOrigin::Sedimentary, 0xd8d5c8U, 0.94, 2100.0, 25.0, 34.0, 0.30, 1.0e-6, 1.2, 850.0, 1500.0, 1800.0));
    setEntry(MaterialIdentifier::Basalt, makeSilicateIgneousRock("Basalt", 0x3b3d42U, 0.84, 0.95, 2950.0, 180.0, 48.0, 1.8, 860.0, 1320.0, 1520.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::Timber, makeNonMeltingOrganicSolid("Timber", 0x735135U, 0.90, 0.90, 650.0, 45.0, 35.0, 0.45, 1.0e-7, 0.14, 1700.0));
    setEntry(MaterialIdentifier::Leaf, makeOrganicGranular("Leaf", 0x3d6b2eU, 0.94, 280.0, 36.0, 0.5, 0.70, 5.0e-4, 0.15, 2200.0, 1.0e-2));
    // Bedrock: generic mafic lower-crustal basement (Basalt GRD08 dry VFT melt proxy).
    setEntry(MaterialIdentifier::Bedrock, makeSilicateIgneousRock("Bedrock", 0x2c2f36U, 0.86, 0.94, 3050.0, 240.0, 52.0, 3.0, 820.0, 1400.0, 1950.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::Sand, makeSilicateGranular("Sand", 0xc3a478U, 0.98, 0.92, 1600.0, 33.0, 0.0, 0.35, 1.0e-4, 0.30, 830.0, 1450.0, 1900.0, 5.0e-4));
    // 11: Liquid Water at 293.15 K, 101.325 kPa (Wagner & Pruss 2002 IAPWS-95 rho=998 kg/m^3, c_p=4182 J/(kg*K);
    // Feistel 2003 L_f=333.5 kJ/kg near triple point; Kestin et al. 1978 eta=1.002e-3 Pa*s;
    // Vargaftik et al. 1983 sigma=0.0728 N/m at 293.15 K; Salisbury & D'Aria 1992 emissivity 0.96).
    // Visible-light refractive index 1.333 from Pharr, Jakob & Humphreys (2018), section 8.2.
    setEntry(MaterialIdentifier::Water, makeLiquid("Water", RheologyModel::NewtonianFluid, 0x2f939bU, 0.12, 0.96, 0.78, 998.0, 293.15, 0.598, 4182.0, 273.15, 273.15, pureWaterIceLatentHeatFusionJoulesPerKilogram, 1.002e-3, 0.0728, SilicateMeltVogelFulcherParameters{0.0, 0.0, 0.0}, 1.333));

    // Igneous & metamorphic core rocks
    setEntry(MaterialIdentifier::Granite, makeSilicateIgneousRock("Granite", 0x9b948bU, 0.80, 0.92, 2680.0, 160.0, 48.0, 2.9, 790.0, 980.0, 1320.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Gneiss, makeSilicateCrustalRock("Gneiss", MaterialOrigin::Metamorphic, 0x767470U, 0.82, 0.92, 2750.0, 175.0, 47.0, 0.008, 1.0e-10, 2.8, 800.0, 1020.0, 1380.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Schist, makeSilicateCrustalRock("Schist", MaterialOrigin::Metamorphic, 0x62666bU, 0.84, 0.93, 2700.0, 95.0, 38.0, 0.02, 1.0e-9, 2.4, 820.0, 1050.0, 1420.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherDaciteDry));
    // Quartzite: high-SiO2 metamorphic rock mapped to anhydrous Rhyolite end-member VFT (pure SiO2 lies outside GRD08 Al2O3/alkali range).
    setEntry(MaterialIdentifier::Quartzite, makeSilicateCrustalRock("Quartzite", MaterialOrigin::Metamorphic, 0xc7c2b8U, 0.76, 0.91, 2650.0, 240.0, 52.0, 0.005, 1.0e-11, 5.2, 740.0, 1600.0, 1980.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Marble, makeCarbonateRock("Marble", MaterialOrigin::Metamorphic, 0xe3dfd6U, 0.65, 2710.0, 110.0, 44.0, 0.01, 1.0e-10, 2.7, 860.0, 1500.0, 1780.0));
    setEntry(MaterialIdentifier::Andesite, makeSilicateIgneousRock("Andesite", 0x5c5e63U, 0.83, 0.94, 2740.0, 155.0, 46.0, 2.1, 840.0, 1180.0, 1460.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Tuff, makeSilicateCrustalRock("Tuff", MaterialOrigin::Igneous, 0x8e8373U, 0.94, 0.94, 1850.0, 30.0, 36.0, 0.28, 1.0e-6, 1.0, 880.0, 1150.0, 1450.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Peridotite, makeSilicateIgneousRock("Peridotite", 0x4f5a34U, 0.82, 0.94, 3300.0, 200.0, 50.0, 4.0, 1200.0, 1400.0, 2000.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherPeridotiteDry));

    // Sedimentary rocks
    setEntry(MaterialIdentifier::Sandstone, makeSilicateCrustalRock("Sandstone", MaterialOrigin::Sedimentary, 0xb89a6eU, 0.90, 0.92, 2320.0, 75.0, 40.0, 0.16, 1.0e-5, 2.3, 830.0, 1450.0, 1880.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Conglomerate, makeSilicateCrustalRock("Conglomerate", MaterialOrigin::Sedimentary, 0x8f7c66U, 0.92, 0.93, 2380.0, 65.0, 42.0, 0.14, 2.0e-5, 2.0, 840.0, 1420.0, 1820.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Mudstone, makeSilicateCrustalRock("Mudstone", MaterialOrigin::Sedimentary, 0x6b6054U, 0.90, 0.94, 2350.0, 38.0, 30.0, 0.10, 1.0e-10, 1.5, 880.0, 1320.0, 1680.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Limestone, makeCarbonateRock("Limestone", MaterialOrigin::Sedimentary, 0xc4beaeU, 0.84, 2560.0, 95.0, 42.0, 0.08, 1.0e-7, 2.2, 840.0, 1500.0, 1820.0));
    setEntry(MaterialIdentifier::RockSalt, makeEvaporiteSaltRock());
    setEntry(MaterialIdentifier::Coal, makeNonMeltingOrganicSolid("Coal", 0x222326U, 0.72, 0.95, 1380.0, 22.0, 32.0, 0.06, 1.0e-8, 0.28, 1260.0));

    // Granular regolith, sediments, snow & ice
    setEntry(MaterialIdentifier::Scree, makeSilicateGranular("Scree", 0x6c6a66U, 0.95, 0.94, 1750.0, 37.0, 0.0, 0.38, 1.0e-2, 0.80, 830.0, 1350.0, 1750.0, 5.0e-2));
    setEntry(MaterialIdentifier::Gravel, makeSilicateGranular("Gravel", 0x807c75U, 0.95, 0.94, 1720.0, 36.0, 0.0, 0.34, 5.0e-3, 0.70, 830.0, 1380.0, 1780.0, 1.0e-2));
    setEntry(MaterialIdentifier::Silt, makeSilicateGranular("Silt", 0x9c8b75U, 0.95, 0.94, 1550.0, 29.0, 2.0, 0.42, 5.0e-6, 0.50, 860.0, 1400.0, 1800.0, 3.0e-5));
    setEntry(MaterialIdentifier::Till, makeSilicateGranular("Glacial Till", 0x7a756cU, 0.94, 0.94, 1850.0, 35.0, 8.0, 0.28, 1.0e-6, 1.00, 850.0, 1380.0, 1780.0, 2.0e-3));
    setEntry(MaterialIdentifier::Regolith, makeSilicateGranular("Regolith", 0x736c63U, 0.96, 0.94, 1650.0, 35.0, 1.5, 0.38, 5.0e-5, 0.45, 840.0, 1350.0, 1750.0, 1.0e-3));
    setEntry(MaterialIdentifier::Snow, makeDrySnow());
    setEntry(MaterialIdentifier::Ice, makeWaterIce());

    // Generic primitive silicate magma ocean (Solomatov 2000; Lebrun et al. 2013; GRD08 dry pyrolite VFT)
    setEntry(MaterialIdentifier::SilicateMagma, makeLiquid("Silicate Magma", RheologyModel::VogelFulcherTammannMelt, 0xff6a1aU, 0.50, 0.96, 0.0, 2900.0, 2200.0, 1.5, 1200.0, 1400.0, 1750.0, maficSilicateLatentHeatFusionJoulesPerKilogram, 0.05, silicateMeltSurfaceTensionNewtonsPerMeter, vogelFulcherPeridotiteDry));
    // Kimberlite: uses anhydrous ultramafic Komatiite GRD08 proxy (volatile CO2-rich kimberlite melts lie outside GRD08).
    setEntry(MaterialIdentifier::Kimberlite, makeSilicateIgneousRock("Kimberlite", 0x3f474dU, 0.86, 0.94, 2880.0, 140.0, 45.0, 2.4, 880.0, 1320.0, 1680.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherKomatiiteDry));
    setEntry(MaterialIdentifier::IronFormation, makeFerrousOreRock("Iron Formation", MaterialOrigin::Sedimentary, 0x6b2f26U, 0.78, 3600.0, 210.0, 48.0, 1.0e-10, 4.5, 680.0, 1500.0, 1810.0));
    setEntry(MaterialIdentifier::OreVein, makeFerrousOreRock("Ore Vein", MaterialOrigin::Metamorphic, 0x8f7742U, 0.60, 4100.0, 145.0, 46.0, 1.0e-9, 5.0, 620.0, 1350.0, 1680.0));
    // Silica Sinter: high-SiO2 hydrothermal silica deposit mapped to anhydrous Rhyolite VFT proxy.
    setEntry(MaterialIdentifier::Sinter, makeSilicateCrustalRock("Silica Sinter", MaterialOrigin::Sedimentary, 0xd9d2c5U, 0.88, 0.91, 1950.0, 35.0, 38.0, 0.25, 1.0e-5, 1.1, 840.0, 1550.0, 1900.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Travertine, makeCarbonateRock("Travertine", MaterialOrigin::Sedimentary, 0xd4c3a3U, 0.85, 2250.0, 55.0, 40.0, 0.18, 2.0e-5, 1.7, 850.0, 1500.0, 1800.0));
    setEntry(MaterialIdentifier::Ignimbrite, makeSilicateIgneousRock("Ignimbrite", 0x998b7cU, 0.90, 0.92, 2150.0, 65.0, 41.0, 1.4, 860.0, 1080.0, 1380.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherGraniteDry));
    setEntry(MaterialIdentifier::Hyaloclastite, makeSilicateIgneousRock("Hyaloclastite", 0x4a433dU, 0.92, 0.95, 2200.0, 42.0, 38.0, 1.2, 880.0, 1300.0, 1520.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::PillowLava, makeSilicateIgneousRock("Pillow Lava", 0x33363bU, 0.80, 0.95, 2900.0, 165.0, 46.0, 1.8, 860.0, 1320.0, 1520.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));
    setEntry(MaterialIdentifier::LapilliTuff, makeSilicateCrustalRock("Lapilli Tuff", MaterialOrigin::Igneous, 0x786e64U, 0.95, 0.94, 1750.0, 24.0, 36.0, 0.32, 5.0e-5, 0.9, 880.0, 1180.0, 1480.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::VolcanicAsh, makeSilicateGranular("Volcanic Ash", 0x6b6966U, 0.97, 0.94, 1100.0, 34.0, 1.0, 0.52, 2.0e-5, 0.35, 860.0, 1150.0, 1450.0, 1.0e-4));
    setEntry(MaterialIdentifier::BakedEarth, makeSilicateCrustalRock("Baked Earth", MaterialOrigin::Metamorphic, 0x8f4c35U, 0.92, 0.94, 1900.0, 32.0, 38.0, 0.20, 1.0e-6, 1.1, 880.0, 1350.0, 1700.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherAndesiteDry));
    setEntry(MaterialIdentifier::Hornfels, makeSilicateCrustalRock("Hornfels", MaterialOrigin::Metamorphic, 0x454347U, 0.78, 0.94, 2800.0, 210.0, 50.0, 0.008, 1.0e-11, 2.6, 820.0, 1280.0, 1620.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasalticAndesiteDry));
    setEntry(MaterialIdentifier::BasalticAndesite, makeSilicateIgneousRock("Basaltic Andesite", 0x4c4e54U, 0.84, 0.94, 2820.0, 165.0, 47.0, 1.9, 850.0, 1250.0, 1500.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasalticAndesiteDry));
    setEntry(MaterialIdentifier::Dacite, makeSilicateIgneousRock("Dacite", 0x7c7a78U, 0.82, 0.93, 2650.0, 145.0, 46.0, 2.3, 830.0, 1080.0, 1380.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherDaciteDry));
    setEntry(MaterialIdentifier::Rhyolite, makeSilicateIgneousRock("Rhyolite", 0xb8a69aU, 0.80, 0.92, 2520.0, 135.0, 46.0, 2.5, 820.0, 960.0, 1280.0, felsicSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherRhyoliteDry));
    setEntry(MaterialIdentifier::Komatiite, makeSilicateIgneousRock("Komatiite", 0x424a36U, 0.84, 0.94, 3150.0, 195.0, 49.0, 3.2, 1150.0, 1420.0, 1880.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherKomatiiteDry));
    // Eclogite: high-pressure basaltic protolith mapped to anhydrous MORB Basalt GRD08 VFT melt.
    setEntry(MaterialIdentifier::Eclogite, makeSilicateCrustalRock("Eclogite", MaterialOrigin::Metamorphic, 0x4e664bU, 0.76, 0.94, 3450.0, 230.0, 51.0, 0.004, 1.0e-11, 3.5, 820.0, 1450.0, 1820.0, maficSilicateLatentHeatFusionJoulesPerKilogram, vogelFulcherBasaltDry));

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
        properties.rheologyModel = hasSilicateVogelFulcherModel
            ? RheologyModel::VogelFulcherTammannMelt
            : RheologyModel::NewtonianFluid;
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

double computeDynamicViscosityPascalSeconds(
    MaterialIdentifier materialIdentifier,
    double temperatureKelvin
) noexcept {
    const MaterialProperties properties = getMaterialProperties(materialIdentifier);
    switch (properties.rheologyModel) {
        case RheologyModel::NewtonianFluid: {
            if (extractBaseMaterial(materialIdentifier) == MaterialIdentifier::Water) {
                return computeLiquidWaterViscosityPascalSeconds(temperatureKelvin);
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
