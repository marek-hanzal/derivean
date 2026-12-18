#pragma once
#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include <array>

namespace derivean::simulation::thermodynamics {
// Data-driven planetary material parameters for 0-20,000 K and 0-1,000 GPa.
// Adding a material adds one table entry here.
// Thermal, radiative, and radiogenic constants are documented in docs/credits.md#planetary-thermal-evolution-v6:
// - Iron conductivity: Stacey & Loper (2007), Konopkova et al. (2016) (cf. Pozzo et al. 2012).
// - Iron emissivity & Bond albedo: Touloukian & DeWitt (1970), Watanabe et al. (2003), Shepard et al. (2017).
// - Forsterite conductivity: Clauser & Huenges (1995), Hofmeister (1999).
// - Forsterite IR emissivity & Bond albedo: Christensen et al. (2000), Vasavada et al. (2012).
// - Bulk Silicate Earth (BSE) radiogenic isotopes (238U, 235U, 232Th, 40K): Turcotte & Schubert (2014) Table 4.2
//   verbatim (total present-day BSE ~7.39e-12 W/kg; cf. McDonough & Sun 1995 ~4.91e-12 W/kg); 0 W/kg in iron.
// Mechanical phase-mobility and pressure-dependent creep parameters are documented in
// docs/credits.md#radial-differentiation-and-isostasy-v6 and #mantle-convection-and-crustal-tectonics-v6:
// - Liquid iron viscosity (~1e-2 Pa*s): de Wijs et al. (1998); solid iron diffusion creep
//   (E* = 251 kJ/mol, V* = 3.0e-6 m^3/mol, reference 1e18 Pa*s at 1600 K, 0 Pa): Frost & Ashby (1982).
// - Liquid ultramafic silicate viscosity (~1.0 Pa*s): Liebske et al. (2005), Rubie et al. (2003);
//   solid mantle creep (E* = 300 kJ/mol, effective mantle V* = 4.0e-6 m^3/mol bridging upper-mantle olivine
//   and lower-mantle perovskite, reference 1e21 Pa*s at 1600 K, 0 Pa): Karato & Wu (1993), Yamazaki & Karato (2001).
// - Rheological solid-liquid transition melt fraction (~0.40): Costa et al. (2009), Rubie et al. (2003).
// - Characteristic dispersed droplet length scale (~0.01 m): Stevenson (1990), Rubie et al. (2003).
// Brittle failure parameters are documented in docs/credits.md#mantle-convection-and-crustal-tectonics-v6:
// - Rock internal friction coefficient (0.60) and intact-to-fractured cohesion (20 MPa): Byerlee (1978),
//   Anderson (1905), Turcotte & Schubert (2014).
// - Metallic iron-alloy reference friction (0.30) and cohesion (50 MPa).
inline constexpr MaterialEquationOfState ironEquationOfState{
    .component = ironComponent,
    .solidus = {.referenceTemperatureKelvin = 1811.0, .pressureScalePascals = 25.0e9, .exponent = 0.42},
    .liquidus = std::nullopt,
    .meltingBandKelvin = 50.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 650.0,
    .latentHeatOfFusionJoulesPerKilogram = 2.47e5,
    .referenceDensityKilogramsPerCubicMeter = 7874.0,
    .referenceBulkModulusPascals = 165.0e9,
    .bulkModulusPressureDerivative = 5.0,
    .thermalExpansionCoefficientPerKelvin = 3.5e-5,
    .meltingExpansionFraction = 0.03,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 40.0,
    .surfaceThermalEmissivity = 0.35,
    .surfaceBondAlbedo = 0.20,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = {},
    .liquidViscosityPascalSeconds = 1.0e-2,
    .solidReferenceViscosityPascalSeconds = 1.0e18,
    .solidActivationEnergyJoulesPerMole = 2.51e5,
    .activationVolumeCubicMetersPerMole = 3.0e-6,
    .solidReferenceTemperatureKelvin = 1600.0,
    .solidReferencePressurePascals = 0.0,
    .highPressureCreepTransitionPressurePascals = 0.0,
    .highPressureCreepTransitionWidthPascals = 0.0,
    .highPressureCreepViscosityMultiplier = 1.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.05,
    .characteristicDropletDiameterMeters = 0.01,
    .internalFrictionCoefficient = 0.30,
    .cohesionPascals = 50.0e6,
    .matteAlbedoRed = 0.18,
    .matteAlbedoGreen = 0.19,
    .matteAlbedoBlue = 0.21,
    .conservedChemicalFamily = metallicChemicalFamily,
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

// Mantle peridotite equation of state (retained under forsteriteComponent key for archive/ABI stability;
// dry peridotite solidus/liquidus aligned to Katz, Spiegelman & Langmuir 2003 Table 2 at 0..3 GPa [~1370..1703 K]
// and Fiquet et al. 2010 at 135 GPa CMB [~4350 K solidus, ~5400 K liquidus vs 5400 +/- 150 K], with
// T_liquidus > T_solidus + 50 K across 0..1000 GPa).
inline constexpr MaterialEquationOfState forsteriteEquationOfState{
    .component = forsteriteComponent,
    .solidus = {.referenceTemperatureKelvin = 1370.0, .pressureScalePascals = 2.75e9, .exponent = 0.295},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 2000.0, .pressureScalePascals = 9.0e9, .exponent = 0.358},
    .meltingBandKelvin = 50.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 1200.0,
    .latentHeatOfFusionJoulesPerKilogram = 4.5e5,
    .referenceDensityKilogramsPerCubicMeter = 3300.0,
    .referenceBulkModulusPascals = 130.0e9,
    .bulkModulusPressureDerivative = 4.2,
    .thermalExpansionCoefficientPerKelvin = 3.0e-5,
    .meltingExpansionFraction = 0.08,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 4.0,
    .surfaceThermalEmissivity = 0.92,
    .surfaceBondAlbedo = 0.12,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = scaledBulkSilicateRadiogenicIsotopes(1.0),
    .liquidViscosityPascalSeconds = 1.0,
    .solidReferenceViscosityPascalSeconds = 1.0e21,
    .solidActivationEnergyJoulesPerMole = 3.0e5,
    .activationVolumeCubicMetersPerMole = 4.0e-6,
    .solidReferenceTemperatureKelvin = 1600.0,
    .solidReferencePressurePascals = 0.0,
    .highPressureCreepTransitionPressurePascals = 23.5e9,
    .highPressureCreepTransitionWidthPascals = 2.0e9,
    .highPressureCreepViscosityMultiplier = 10.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.02,
    .characteristicDropletDiameterMeters = 0.01,
    .internalFrictionCoefficient = 0.60,
    .cohesionPascals = 20.0e6,
    .matteAlbedoRed = 0.13,
    .matteAlbedoGreen = 0.16,
    .matteAlbedoBlue = 0.10,
    .conservedChemicalFamily = silicateChemicalFamily,
    .partialMeltProductComponent = basaltComponent,
    .partialMeltDifferentiationFraction = 0.85,
    .minimumDifferentiationPressurePascals = 0.0,
    .maximumDifferentiationPressurePascals = 12.0e9,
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

inline constexpr std::array defaultMaterialEquationsOfState{
    ironEquationOfState,     forsteriteEquationOfState, basaltEquationOfState, felsicEquationOfState,
    eclogiteEquationOfState, sulfurEquationOfState,     waterEquationOfState,
};
} // namespace derivean::simulation::thermodynamics
