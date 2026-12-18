#pragma once

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

#include <optional>

namespace derivean::simulation::thermodynamics {

// Water (H2O): condensed ice, liquid, and high-pressure supercritical hydrous equation of state
// (Wagner & Pruss 2002 IAPWS-95; Feistel & Wagner 2006 / IAPWS R10-06(2009) Ice Ih density 916.7 kg/m^3 -> liquid
// water 999.8 kg/m^3 at 273.15 K, 1 bar giving -8.3% melting volume contraction so solid ice floats; Choukroun &
// Grasset 2007 high-pressure ice/water melting curve).
// Smooth monotonic Simon-Glatzel melting curve (T_ref = 273.15 K, P_scale = 0.40 GPa, c = 0.25) spans
// ~273 K at 0 Pa, ~374 K at 1 GPa, ~617 K at 10 GPa, and ~1,931 K at 1,000 GPa without crossing, with
// independent hydrousChemicalFamily = 4U so H2O mass can never transmute into silicates, iron, or sulfur.
inline constexpr MaterialEquationOfState waterEquationOfState{
    .component = waterComponent,
    .solidus = {.referenceTemperatureKelvin = 273.15, .pressureScalePascals = 0.40e9, .exponent = 0.25},
    .liquidus = std::nullopt,
    .meltingBandKelvin = 20.0,
    .specificHeatCapacityJoulesPerKilogramKelvin = 4184.0,
    .latentHeatOfFusionJoulesPerKilogram = 3.335e5,
    .referenceDensityKilogramsPerCubicMeter = 1000.0,
    .referenceBulkModulusPascals = 2.2e9,
    .bulkModulusPressureDerivative = 5.0,
    .thermalExpansionCoefficientPerKelvin = 2.1e-4,
    .meltingExpansionFraction = -0.083,
    .referenceTemperatureKelvin = 300.0,
    .maximumPressurePascals = 1.0e12,
    .maximumTemperatureKelvin = 20000.0,
    .thermalConductivityWattsPerMeterKelvin = 0.60,
    .surfaceThermalEmissivity = 0.96,
    .surfaceBondAlbedo = 0.08,
    .radiogenicReferenceAgeSeconds = chronology::planetGenerationEnd.epochSeconds,
    .radiogenicIsotopes = {},
    .liquidViscosityPascalSeconds = 1.0e-3,
    .solidReferenceViscosityPascalSeconds = 1.0e14,
    .solidActivationEnergyJoulesPerMole = 6.0e4,
    .activationVolumeCubicMetersPerMole = 0.0,
    .solidReferenceTemperatureKelvin = 260.0,
    .solidReferencePressurePascals = 0.0,
    .meltPercolationThreshold = 0.40,
    .porousMeltExtractionThreshold = 0.02,
    .characteristicDropletDiameterMeters = 1.0e-3,
    .internalFrictionCoefficient = 0.20,
    .cohesionPascals = 1.0e6,
    .matteAlbedoRed = 0.08,
    .matteAlbedoGreen = 0.14,
    .matteAlbedoBlue = 0.20,
    .conservedChemicalFamily = hydrousChemicalFamily,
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
    .volatileCondensationTemperatureKelvin = 373.15,
    .volcanicExsolutionPartitionFactor = 0.25,
};

} // namespace derivean::simulation::thermodynamics
