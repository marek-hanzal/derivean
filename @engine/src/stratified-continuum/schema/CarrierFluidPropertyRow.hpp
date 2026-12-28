#pragma once

namespace derivean::engine::stratifiedContinuum {

// 100% data-driven constitutive row describing one general pore carrier fluid
// (aqueous, saline, hydrothermal, or high-solidus silicate melt).
struct CarrierFluidPropertyRow {
    double fluidDensityKilogramsPerCubicMeter = 1'000.0;
    double referenceDynamicViscosityPascalSeconds = 1.0e-3;
    double referenceTemperatureKelvin = 293.15;
    double viscosityThermalActivationKelvin = 1'800.0;
    double soluteViscositySensitivityCubicMetersPerKilogram = 1.5e-3;
    double refractiveIndex = 1.333;
    double surfaceTensionNewtonsPerMeter = 0.0728;
    double solidusTemperatureKelvin = 273.15;
    double liquidusTemperatureKelvin = 273.15;
    double solidificationRatePerSecond = 0.0;
    double solidifiedDensityKilogramsPerCubicMeter = 2'850.0;
    double solidifiedCementationContribution = 0.90;
    double evaporationRateMetersPerSecond = 0.0;
    bool canSolidifyIntoMatrix = false;
};

} // namespace derivean::engine::stratifiedContinuum
