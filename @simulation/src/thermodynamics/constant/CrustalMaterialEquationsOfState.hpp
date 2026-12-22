#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/CrustalSilicateEquationsOfState.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

namespace derivean::simulation::thermodynamics {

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
