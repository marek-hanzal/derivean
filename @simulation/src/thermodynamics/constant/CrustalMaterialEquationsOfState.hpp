// Cohesive dry crustal-geology species equation-of-state catalog (256 lines): defines basalt, felsic/granite,
// high-pressure eclogite, and volatile sulfur reference densities, solidus/liquidus curves, creep, and reactions.
#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

namespace derivean::simulation::thermodynamics {

// Helper scaling Bulk Silicate Earth (Turcotte & Schubert 2014 Table 4.2; McDonough & Sun 1995) radiogenic
// concentrations for differentiated crustal rocks (Rudnick & Gao 2003): ~2x BSE in basalt/eclogite, ~8x in granite.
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

// Basalt: mafic partial-melt product of mantle peridotite (Takahashi 1986; Yasuda et al. 1994; Christensen & Mooney
// 1995; Mackwell et al. 1998; Giordano, Russell & Dingwell 2008; Ito & Kennedy 1971; Ahrens & Schubert 1975).
inline constexpr MaterialEquationOfState basaltEquationOfState{
    .component = basaltComponent,
    .solidus = {.referenceTemperatureKelvin = 1320.0, .pressureScalePascals = 12.0e9, .exponent = 0.42},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1520.0, .pressureScalePascals = 14.0e9, .exponent = 0.40},
    .meltingBandKelvin = 50.0,
    // High-temperature Dulong-Petit silicate specific heat capacity (~1,250 J/(kg*K); Richet & Bottinga 1986; Lesher
    // & Spera 2015) matching forsterite so conservative constant-energy petrology never creates artificial heat.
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
    .solidActivationEnergyJoulesPerMole = 2.76e5,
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
    // Midpoint pressure (~0.25 GPa, ~0.50 GPa / 5.0 kbar at Moho base of ~17 km thickened mafic crust; Beard &
    // Lofgren 1991 3-6.9 kbar; Rapp & Watson 1995 metabasalt dehydration melting onset) keeps normal oceanic basalt
    // mafic across deep time while differentiating thickened convergent arcs and mafic plateaus into buoyant felsic
    // cratons with complementary dense eclogitic restite.
    .minimumDifferentiationPressurePascals = 0.25e9,
    .maximumDifferentiationPressurePascals = 4.5e9,
    .metamorphicProductComponent = eclogiteComponent,
    // Ito & Kennedy (1971) garnet-granulite/eclogite densification boundary (~1.2 GPa at 1,000 K, slope 1.6 MPa/K).
    .metamorphicTransitionPressurePascals = 1.2e9,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 1.6e6,
    .metamorphicMinimumReactionTemperatureKelvin = 680.0,
    .metamorphicTimescaleSeconds = 5.0e6 * chronology::secondsPerJulianYear,
    .metamorphicConvertsAbovePressure = true,
    .volatileCondensationTemperatureKelvin = 0.0,
    .volcanicExsolutionPartitionFactor = 0.0,
};

// Felsic / granite: buoyant differentiated silicic continental crust (Christensen & Mooney 1995; Rudnick & Gao 2003;
// Rapp & Watson 1995; Gleason & Tullis 1995; Giordano, Russell & Dingwell 2008). High liquid melt viscosity (~1e6 Pa*s)
// forms steep volcanic domes; low density (2,680 kg/m^3) lifts continents 4-6 km above basalt basins via Airy isostasy.
inline constexpr MaterialEquationOfState felsicEquationOfState{
    .component = felsicComponent,
    .solidus = {.referenceTemperatureKelvin = 1120.0, .pressureScalePascals = 10.0e9, .exponent = 0.38},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1320.0, .pressureScalePascals = 12.0e9, .exponent = 0.36},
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
    .surfaceBondAlbedo = 0.48,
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

// Eclogite: dense high-pressure metamorphic basalt (Ito & Kennedy 1971; Ahrens & Schubert 1975; Jin et al. 2001).
// Negative buoyancy (3,480 vs 3,300 kg/m^3 mantle) generates genuine slab pull; cold exhumation preserves blue-grey
// metamorphic collision sutures in mountain cores.
inline constexpr MaterialEquationOfState eclogiteEquationOfState{
    .component = eclogiteComponent,
    .solidus = {.referenceTemperatureKelvin = 1380.0, .pressureScalePascals = 13.0e9, .exponent = 0.44},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1600.0, .pressureScalePascals = 15.0e9, .exponent = 0.42},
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
    .metamorphicTransitionPressurePascals = 1.1e9,
    .metamorphicTransitionTemperatureKelvin = 1000.0,
    .metamorphicClapeyronSlopePascalsPerKelvin = 1.6e6,
    .metamorphicMinimumReactionTemperatureKelvin = 780.0,
    .metamorphicTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear,
    .metamorphicConvertsAbovePressure = false,
    .volatileCondensationTemperatureKelvin = 0.0,
    .volcanicExsolutionPartitionFactor = 0.0,
};

// Sulfur: dry volcanic sulfide / elemental sulfur volatile condensate (Meyer 1976; Boehler 1992; Kargel et al. 1999;
// Fegley & Zolotov 2000). Solid as sulfide in cool lithosphere (<1050 K), mobilizes in hot magma, exsolves during
// volcanic eruptions, and condenses below 717.8 K into ochre-yellow aprons and stratigraphic marker horizons.
inline constexpr MaterialEquationOfState sulfurEquationOfState{
    .component = sulfurComponent,
    .solidus = {.referenceTemperatureKelvin = 1050.0, .pressureScalePascals = 6.0e9, .exponent = 0.35},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 1260.0, .pressureScalePascals = 8.0e9, .exponent = 0.35},
    .meltingBandKelvin = 50.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 710.0,
    .latentHeatOfFusionJoulesPerKilogram = 5.38e4,
    .referenceDensityKilogramsPerCubicMeter = 2070.0,
    .referenceBulkModulusPascals = 18.0e9,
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
    .volatileCondensationTemperatureKelvin = 717.8,
    .volcanicExsolutionPartitionFactor = 12.0,
};

} // namespace derivean::simulation::thermodynamics
