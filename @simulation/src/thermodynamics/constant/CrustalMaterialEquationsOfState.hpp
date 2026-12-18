// Cohesive dry crustal-geology species equation-of-state catalog (266 lines): defines basalt, felsic/granite,
// high-pressure eclogite, and volatile sulfur reference densities, solidus/liquidus curves, creep, and reactions.
#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

namespace derivean::simulation::thermodynamics {

// Helper scaling Bulk Silicate Earth radiogenic concentrations from Turcotte & Schubert (2014) Table 4.2 verbatim
// (30.8 ppb 238U, 0.22 ppb 235U, 124 ppb 232Th, 36.9 ppb 40K -> 7.39e-12 W/kg; cf. McDonough & Sun 1995 ~4.91e-12
// W/kg). Differentiated crustal enrichment factors (~2x BSE basalt/eclogite, ~8x volume-diluted coarse-shell felsic
// vs Rudnick & Gao 2003 ~42x bulk / ~82x upper continental crust) strictly conserve total silicate-family radiogenic
// inventory via depleted-mantle mass balance (Lyubetskaya & Korenaga 2007) in ComputeRadiogenicHeating.
[[nodiscard]] constexpr std::array<RadiogenicIsotope, 4> scaledBulkSilicateRadiogenicIsotopes(
    double enrichmentFactor) noexcept {
    return {{
        {.presentHeatProductionWattsPerKilogram = enrichmentFactor * 9.46e-5 * 30.8e-9,
         .halfLifeSeconds = 4.47e9 * chronology::secondsPerJulianYear},
        {.presentHeatProductionWattsPerKilogram = enrichmentFactor * 5.69e-4 * 0.22e-9,
         .halfLifeSeconds = 7.04e8 * chronology::secondsPerJulianYear},
        {.presentHeatProductionWattsPerKilogram = enrichmentFactor * 2.64e-5 * 124.0e-9,
         .halfLifeSeconds = 1.40e10 * chronology::secondsPerJulianYear},
        {.presentHeatProductionWattsPerKilogram = enrichmentFactor * 2.92e-5 * 36.9e-9,
         .halfLifeSeconds = 1.25e9 * chronology::secondsPerJulianYear},
    }};
}

// Basalt: mafic partial-melt product of mantle peridotite (Takahashi 1986; Yasuda et al. 1994 anhydrous MORB solidus
// ~2,020-2,050 K at 10 GPa; Christensen & Mooney 1995; Mackwell, Zimmerman & Kohlstedt 1998 dry diabase Q = 485
// kJ/mol; Giordano, Russell & Dingwell 2008; Ito & Kennedy 1971 plagioclase-out eclogite 1.85 GPa @ 1,000 K, slope
// 2.0 MPa/K; Ahrens & Schubert 1975). Matched solidus/liquidus exponents keep T_liquidus(P) > T_solidus(P) + 50 K
// across 0..1000 GPa without crossing.
inline constexpr MaterialEquationOfState basaltEquationOfState{
    .component = basaltComponent,
    .solidus = {.referenceTemperatureKelvin = 1320.0, .pressureScalePascals = 12.0e9, .exponent = 0.70},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1520.0, .pressureScalePascals = 14.0e9, .exponent = 0.70},
    .meltingBandKelvin = 50.0,
    // High-temperature Dulong-Petit mafic silicate specific heat (~1,250 J/(kg*K); Richet & Bottinga 1986; Lesher &
    // Spera 2015).
    .specificHeatCapacityJoulesPerKilogramKelvin = 1250.0,
    .latentHeatOfFusionJoulesPerKilogram = 5.5e5,
    .referenceDensityKilogramsPerCubicMeter = 2950.0,
    .referenceBulkModulusPascals = 75.0e9,
    .bulkModulusPressureDerivative = 4.5,
    .thermalExpansionCoefficientPerKelvin = 2.8e-5,
    .meltingExpansionFraction = 0.09,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 2.5,
    .surfaceThermalEmissivity = 0.94,
    .surfaceBondAlbedo = 0.08,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = scaledBulkSilicateRadiogenicIsotopes(2.0),
    .liquidViscosityPascalSeconds = 100.0,
    .solidReferenceViscosityPascalSeconds = 2.0e20,
    .solidActivationEnergyJoulesPerMole = 4.85e5,
    .activationVolumeCubicMetersPerMole = 3.0e-6,
    .solidReferenceTemperatureKelvin = 1400.0,
    .solidReferencePressurePascals = 0.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.02,
    .characteristicDropletDiameterMeters = 0.01,
    .internalFrictionCoefficient = 0.60,
    .cohesionPascals = 20.0e6,
    .matteAlbedoRed = 0.085,
    .matteAlbedoGreen = 0.082,
    .matteAlbedoBlue = 0.080,
    .conservedChemicalFamily = silicateChemicalFamily,
    .partialMeltProductComponent = felsicComponent,
    // Rapp & Watson (1995) hydrous/amphibolite basalt anatexis yields ~25-35% buoyant TTG/felsic melt while leaving
    // complementary dense garnet-pyroxenite/eclogitic restite (~65-75%) in the lower crust.
    .partialMeltDifferentiationFraction = 0.30,
    // Rapp & Watson (1995) and Moyen & Martin (2012) lower-crustal metabasalt dehydration melting onset (~0.90 GPa,
    // ~31 km Moho depth, within Rapp & Watson 8-10 kbar garnet-bearing amphibolite onset): normal oceanic basalt and
    // thin flood-basalt plateaus remain mafic without static in-place anatexis, while genuinely thickened collisional
    // orogens and mature arcs differentiate into felsic crust + restite.
    .minimumDifferentiationPressurePascals = 0.90e9,
    .maximumDifferentiationPressurePascals = 4.5e9,
    .metamorphicProductComponent = eclogiteComponent,
    // Ito & Kennedy (1971) plagioclase-out eclogite boundary (P_Pl-out = -1.46 + 0.020 * T_K kbar => 1.85 GPa at
    // 1,000 K, Clapeyron slope 2.0 MPa/K), separating true dense eclogite from lower-pressure garnet-granulite.
    .metamorphicTransitionPressurePascals = 1.85e9,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 2.0e6,
    .metamorphicMinimumReactionTemperatureKelvin = 680.0,
    .metamorphicTimescaleSeconds = 5.0e6 * chronology::secondsPerJulianYear,
    .metamorphicConvertsAbovePressure = true,
    .volatileCondensationTemperatureKelvin = 0.0,
    .volcanicExsolutionPartitionFactor = 0.0,
};

// Felsic / granite: buoyant differentiated silicic upper continental crust (Christensen & Mooney 1995 upper granitic
// basement 2,680 kg/m^3 vs global mean continental crust 2,830 kg/m^3; Rudnick & Gao 2003; Rapp & Watson 1995;
// Gleason & Tullis 1995; Giordano, Russell & Dingwell 2008). High liquid melt viscosity (~1e6 Pa*s) forms steep
// volcanic domes; low density lifts continents 4-6 km above basalt basins via Airy isostasy.
inline constexpr MaterialEquationOfState felsicEquationOfState{
    .component = felsicComponent,
    .solidus = {.referenceTemperatureKelvin = 1120.0, .pressureScalePascals = 10.0e9, .exponent = 0.38},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1320.0, .pressureScalePascals = 12.0e9, .exponent = 0.38},
    .meltingBandKelvin = 50.0,
    // High-temperature Dulong-Petit silicic specific heat (~1,250 J/(kg*K); mean atomic mass 20.15 g/mol, Richet &
    // Bottinga 1986) matching mafic/ultramafic parents under zero-offset constant-energy differentiation.
    .specificHeatCapacityJoulesPerKilogramKelvin = 1250.0,
    .latentHeatOfFusionJoulesPerKilogram = 5.0e5,
    .referenceDensityKilogramsPerCubicMeter = 2680.0,
    .referenceBulkModulusPascals = 55.0e9,
    .bulkModulusPressureDerivative = 4.0,
    .thermalExpansionCoefficientPerKelvin = 2.4e-5,
    .meltingExpansionFraction = 0.07,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 3.0,
    .surfaceThermalEmissivity = 0.90,
    // Dry granite / granodiorite broadband Bond albedo (~0.18-0.30; Kokaly et al. 2017 USGS Spectral Library).
    .surfaceBondAlbedo = 0.26,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = scaledBulkSilicateRadiogenicIsotopes(8.0),
    .liquidViscosityPascalSeconds = 1.0e6,
    .solidReferenceViscosityPascalSeconds = 5.0e19,
    .solidActivationEnergyJoulesPerMole = 2.23e5,
    .activationVolumeCubicMetersPerMole = 2.0e-6,
    .solidReferenceTemperatureKelvin = 1200.0,
    .solidReferencePressurePascals = 0.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.03,
    .characteristicDropletDiameterMeters = 0.01,
    .internalFrictionCoefficient = 0.60,
    .cohesionPascals = 20.0e6,
    .matteAlbedoRed = 0.54,
    .matteAlbedoGreen = 0.47,
    .matteAlbedoBlue = 0.41,
    .conservedChemicalFamily = silicateChemicalFamily,
    .partialMeltProductComponent = noComponentKey,
    .partialMeltDifferentiationFraction = 0.0,
    .minimumDifferentiationPressurePascals = 0.0,
    .maximumDifferentiationPressurePascals = 1.0e12,
    .metamorphicProductComponent = noComponentKey,
    .metamorphicTransitionPressurePascals = 0.0,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 0.0,
    .metamorphicMinimumReactionTemperatureKelvin = 650.0,
    .metamorphicTimescaleSeconds = 0.0,
    .metamorphicConvertsAbovePressure = true,
    .volatileCondensationTemperatureKelvin = 0.0,
    .volcanicExsolutionPartitionFactor = 0.0,
};

// Eclogite: dense high-pressure metamorphic basalt (Ito & Kennedy 1971; Ahrens & Schubert 1975; Jin et al. 2001
// omphacite Q = 289 kJ/mol with garnet-bearing eclogite aggregate adjustment to 310 kJ/mol). Negative buoyancy
// (3,480 vs 3,300 kg/m^3 mantle) generates genuine slab pull; cold exhumation preserves blue-grey metamorphic sutures.
inline constexpr MaterialEquationOfState eclogiteEquationOfState{
    .component = eclogiteComponent,
    .solidus = {.referenceTemperatureKelvin = 1380.0, .pressureScalePascals = 13.0e9, .exponent = 0.44},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1600.0, .pressureScalePascals = 15.0e9, .exponent = 0.44},
    .meltingBandKelvin = 50.0,
    // Same bulk silicate chemistry as basalt: Dulong-Petit specific heat 1,250 J/(kg*K) so solid-state basalt <->
    // eclogite transformation introduces zero spurious heat at constant internal energy.
    .specificHeatCapacityJoulesPerKilogramKelvin = 1250.0,
    .latentHeatOfFusionJoulesPerKilogram = 5.5e5,
    .referenceDensityKilogramsPerCubicMeter = 3480.0,
    .referenceBulkModulusPascals = 135.0e9,
    .bulkModulusPressureDerivative = 4.3,
    .thermalExpansionCoefficientPerKelvin = 2.7e-5,
    .meltingExpansionFraction = 0.09,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 3.5,
    .surfaceThermalEmissivity = 0.92,
    .surfaceBondAlbedo = 0.24,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = scaledBulkSilicateRadiogenicIsotopes(2.0),
    .liquidViscosityPascalSeconds = 100.0,
    .solidReferenceViscosityPascalSeconds = 8.0e20,
    .solidActivationEnergyJoulesPerMole = 3.10e5,
    .activationVolumeCubicMetersPerMole = 3.5e-6,
    .solidReferenceTemperatureKelvin = 1500.0,
    .solidReferencePressurePascals = 0.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.02,
    .characteristicDropletDiameterMeters = 0.01,
    .internalFrictionCoefficient = 0.62,
    .cohesionPascals = 25.0e6,
    .matteAlbedoRed = 0.24,
    .matteAlbedoGreen = 0.28,
    .matteAlbedoBlue = 0.34,
    .conservedChemicalFamily = silicateChemicalFamily,
    .partialMeltProductComponent = basaltComponent,
    .partialMeltDifferentiationFraction = 0.85,
    .minimumDifferentiationPressurePascals = 0.0,
    .maximumDifferentiationPressurePascals = 12.0e9,
    .metamorphicProductComponent = basaltComponent,
    .metamorphicTransitionPressurePascals = 1.75e9,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 2.0e6,
    .metamorphicMinimumReactionTemperatureKelvin = 780.0,
    .metamorphicTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear,
    .metamorphicConvertsAbovePressure = false,
    .volatileCondensationTemperatureKelvin = 0.0,
    .volcanicExsolutionPartitionFactor = 0.0,
};

// Sulfur: elemental alpha-S8 volcanic volatile condensate (Meyer 1976; CRC Handbook / RSC; Kargel et al. 1999;
// Fegley & Zolotov 2000; high-pressure sulfide context Boehler 1992). Consistent elemental phase ordering:
// T_melt = 388.36 K < T_boil = 717.76 K at 1 atm (K0 = 7.7 GPa, rho0 = 2,070 kg/m^3, cp = 710 J/(kg*K), L = 53.8
// kJ/kg).
inline constexpr MaterialEquationOfState sulfurEquationOfState{
    .component = sulfurComponent,
    .solidus = {.referenceTemperatureKelvin = 388.36, .pressureScalePascals = 2.0e9, .exponent = 0.35},
    .liquidus = SimonGlatzelCurve{.referenceTemperatureKelvin = 440.0, .pressureScalePascals = 2.0e9, .exponent = 0.35},
    .meltingBandKelvin = 50.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 710.0,
    .latentHeatOfFusionJoulesPerKilogram = 5.38e4,
    .referenceDensityKilogramsPerCubicMeter = 2070.0,
    .referenceBulkModulusPascals = 7.7e9,
    .bulkModulusPressureDerivative = 5.5,
    .thermalExpansionCoefficientPerKelvin = 6.0e-5,
    .meltingExpansionFraction = 0.07,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 0.27,
    .surfaceThermalEmissivity = 0.85,
    .surfaceBondAlbedo = 0.62,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = {},
    .liquidViscosityPascalSeconds = 1.0e-2,
    .solidReferenceViscosityPascalSeconds = 1.0e16,
    .solidActivationEnergyJoulesPerMole = 9.5e4,
    .activationVolumeCubicMetersPerMole = 2.0e-6,
    .solidReferenceTemperatureKelvin = 350.0,
    .solidReferencePressurePascals = 0.0,
    .meltPercolationThreshold = 0.30,
    .porousMeltExtractionThreshold = 0.01,
    .characteristicDropletDiameterMeters = 2.0e-4,
    .internalFrictionCoefficient = 0.45,
    .cohesionPascals = 5.0e6,
    .matteAlbedoRed = 0.76,
    .matteAlbedoGreen = 0.66,
    .matteAlbedoBlue = 0.22,
    .conservedChemicalFamily = volatileChemicalFamily,
    .partialMeltProductComponent = noComponentKey,
    .partialMeltDifferentiationFraction = 0.0,
    .minimumDifferentiationPressurePascals = 0.0,
    .maximumDifferentiationPressurePascals = 1.0e12,
    .metamorphicProductComponent = noComponentKey,
    .metamorphicTransitionPressurePascals = 0.0,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 0.0,
    .metamorphicMinimumReactionTemperatureKelvin = 650.0,
    .metamorphicTimescaleSeconds = 0.0,
    .metamorphicConvertsAbovePressure = true,
    .volatileCondensationTemperatureKelvin = 717.76,
    .volcanicExsolutionPartitionFactor = 12.0,
};

} // namespace derivean::simulation::thermodynamics
