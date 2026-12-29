#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"

namespace derivean::engine::stratifiedContinuum::detail {

void populateDefaultCarrierFluidAndReactiveSpeciesRows(StratifiedContinuumMaterialCatalog& catalog) noexcept {
    // Carrier fluid row 0: Standard dilute aqueous pore fluid (refractive index 1.333, Lekner & Dorf 1988).
    catalog.carrierFluidRows[aqueousCarrierFluidRowIndex] = CarrierFluidPropertyRow{
        .fluidDensityKilogramsPerCubicMeter = 1'000.0,
        .referenceDynamicViscosityPascalSeconds = 1.0e-3,
        .referenceTemperatureKelvin = 293.15,
        .viscosityThermalActivationKelvin = 1'800.0,
        .soluteViscositySensitivityCubicMetersPerKilogram = 1.5e-3,
        .refractiveIndex = 1.333,
        .surfaceTensionNewtonsPerMeter = 0.0728,
        .solidusTemperatureKelvin = 273.15,
        .liquidusTemperatureKelvin = 273.15,
        .solidificationRatePerSecond = 0.0,
        .solidifiedDensityKilogramsPerCubicMeter = 916.7,
        .solidifiedCementationContribution = 0.15,
        .evaporationRateMetersPerSecond = 2.0e-6,
        .canSolidifyIntoMatrix = false,
    };

    // Carrier fluid row 1: Concentrated saline/hydrothermal brine (higher density, viscosity, refractive index).
    catalog.carrierFluidRows[salineBrineCarrierFluidRowIndex] = CarrierFluidPropertyRow{
        .fluidDensityKilogramsPerCubicMeter = 1'180.0,
        .referenceDynamicViscosityPascalSeconds = 1.8e-3,
        .referenceTemperatureKelvin = 293.15,
        .viscosityThermalActivationKelvin = 2'100.0,
        .soluteViscositySensitivityCubicMetersPerKilogram = 2.0e-3,
        .refractiveIndex = 1.375,
        .surfaceTensionNewtonsPerMeter = 0.080,
        .solidusTemperatureKelvin = 252.0,
        .liquidusTemperatureKelvin = 265.0,
        .solidificationRatePerSecond = 0.0,
        .solidifiedDensityKilogramsPerCubicMeter = 2'160.0,
        .solidifiedCementationContribution = 0.40,
        .evaporationRateMetersPerSecond = 1.5e-6,
        .canSolidifyIntoMatrix = false,
    };

    // Carrier fluid row 2: High-solidus silicate melt (Pollack et al. 1973 n = 1.53; solidifies into solid matrix).
    catalog.carrierFluidRows[silicateMeltCarrierFluidRowIndex] = CarrierFluidPropertyRow{
        .fluidDensityKilogramsPerCubicMeter = 2'700.0,
        .referenceDynamicViscosityPascalSeconds = 25.0,
        .referenceTemperatureKelvin = 1'420.0,
        .viscosityThermalActivationKelvin = 16'000.0,
        .soluteViscositySensitivityCubicMetersPerKilogram = 5.0e-3,
        .refractiveIndex = 1.53,
        .surfaceTensionNewtonsPerMeter = 0.35,
        .solidusTemperatureKelvin = 1'240.0,
        .liquidusTemperatureKelvin = 1'450.0,
        .solidificationRatePerSecond = 1.0e-2,
        .solidifiedDensityKilogramsPerCubicMeter = 2'900.0,
        .solidifiedCementationContribution = 0.95,
        .evaporationRateMetersPerSecond = 0.0,
        .canSolidifyIntoMatrix = true,
    };
    catalog.activeCarrierFluidRowCount = 3U;

    // Reactive solute row 0: Retrograde carbonate-like dissolved species (precipitates on warming/depressurization).
    catalog.reactiveSoluteSpeciesRows[retrogradeSolubleSpeciesRowIndex] = ReactiveSoluteSpeciesRow{
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 0.45,
        .referenceTemperatureKelvin = 293.15,
        .solubilityTemperatureSlopePerKelvin = -0.012,
        .solubilityPressureFactorPerMegapascal = 0.08,
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 2.0e-6,
        .activationTemperatureKelvin = 3'500.0,
        .precipitatedSolidDensityKilogramsPerCubicMeter = 2'710.0,
        .cementationEffectiveness = 1.1,
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 200.0,
        .precipitateAlbedoRedGreenBlue = {0.62, 0.59, 0.53},
        .precipitateAlbedoBlendScale = 0.30,
        .precipitateRoughnessDelta = -0.06,
    };

    // Reactive solute row 1: Prograde silica-like dissolved species (precipitates on cooling or evaporation).
    catalog.reactiveSoluteSpeciesRows[progradeSilicaSpeciesRowIndex] = ReactiveSoluteSpeciesRow{
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 0.12,
        .referenceTemperatureKelvin = 293.15,
        .solubilityTemperatureSlopePerKelvin = 0.018,
        .solubilityPressureFactorPerMegapascal = 0.01,
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 4.0e-7,
        .activationTemperatureKelvin = 5'500.0,
        .precipitatedSolidDensityKilogramsPerCubicMeter = 2'650.0,
        .cementationEffectiveness = 1.35,
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 150.0,
        .precipitateAlbedoRedGreenBlue = {0.48, 0.45, 0.41},
        .precipitateAlbedoBlendScale = 0.20,
        .precipitateRoughnessDelta = -0.10,
    };

    // Reactive solute row 2: Ferric-oxide-like cementing species (forms durable caprock/vein cement on evaporation).
    catalog.reactiveSoluteSpeciesRows[ferricOxideSpeciesRowIndex] = ReactiveSoluteSpeciesRow{
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 0.08,
        .referenceTemperatureKelvin = 293.15,
        .solubilityTemperatureSlopePerKelvin = 0.008,
        .solubilityPressureFactorPerMegapascal = 0.02,
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 8.0e-7,
        .activationTemperatureKelvin = 4'200.0,
        .precipitatedSolidDensityKilogramsPerCubicMeter = 5'240.0,
        .cementationEffectiveness = 1.6,
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 120.0,
        .precipitateAlbedoRedGreenBlue = {0.44, 0.16, 0.09},
        .precipitateAlbedoBlendScale = 0.55,
        .precipitateRoughnessDelta = -0.12,
    };

    // Reactive solute row 3: High-solubility evaporite salt species.
    catalog.reactiveSoluteSpeciesRows[evaporiteSaltSpeciesRowIndex] = ReactiveSoluteSpeciesRow{
        .referenceEquilibriumConcentrationKilogramsPerCubicMeter = 120.0,
        .referenceTemperatureKelvin = 293.15,
        .solubilityTemperatureSlopePerKelvin = 0.004,
        .solubilityPressureFactorPerMegapascal = 0.005,
        .referenceKineticRateKilogramsPerSquareMeterPerSecond = 1.5e-5,
        .activationTemperatureKelvin = 2'500.0,
        .precipitatedSolidDensityKilogramsPerCubicMeter = 2'160.0,
        .cementationEffectiveness = 0.65,
        .maximumSoluteConcentrationKilogramsPerCubicMeter = 450.0,
        .precipitateAlbedoRedGreenBlue = {0.72, 0.70, 0.66},
        .precipitateAlbedoBlendScale = 0.45,
        .precipitateRoughnessDelta = -0.14,
    };
    catalog.activeReactiveSoluteSpeciesCount = 4U;
}

} // namespace derivean::engine::stratifiedContinuum::detail
