#pragma once
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include <array>

namespace derivean::simulation::thermodynamics {
// Data-driven planetary material parameters for 0-20,000 K and 0-1,000 GPa.
// Adding a material adds one table entry here.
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
};

inline constexpr MaterialEquationOfState forsteriteEquationOfState{
    .component = forsteriteComponent,
    .solidus = {.referenceTemperatureKelvin = 1400.0, .pressureScalePascals = 14.0e9, .exponent = 0.46},
    .liquidus =
        SimonGlatzelCurve{.referenceTemperatureKelvin = 2000.0, .pressureScalePascals = 22.0e9, .exponent = 0.44},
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
};

inline constexpr std::array defaultMaterialEquationsOfState{ironEquationOfState, forsteriteEquationOfState};
} // namespace derivean::simulation::thermodynamics
