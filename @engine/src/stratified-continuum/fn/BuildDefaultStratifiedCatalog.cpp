#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"

namespace derivean::engine::stratifiedContinuum {

StratifiedContinuumMaterialCatalog buildDefaultStratifiedContinuumCatalog() noexcept {
    StratifiedContinuumMaterialCatalog catalog{};

    // Solid row 0: Permeable granular clastic framework (Sclater & Christie 1980; Bruthans et al. 2014).
    catalog.solidMaterialRows[permeableGranularSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'650.0,
        .characteristicGrainDiameterMeters = 3.0e-4,
        .minimumPorosityFraction = 0.04,
        .maximumPorosityFraction = 0.65,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.05,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.6,
        .vanGenuchtenPoreSizeExponent = 2.4,
        .uncementedTensileStrengthMegapascals = 0.02,
        .cementedTensileStrengthMegapascals = 3.8,
        .shearToTensileStrengthRatio = 2.0,
        .stressLockingScaleMegapascals = 0.25,
        .baselineRecessionRateMetersPerSecond = 2.5e-7,
        .cementationRecessionSuppressionFraction = 0.90,
        .poreSaturationRecessionAmplification = 3.0,
        .brittleDamageRecessionAmplification = 3.5,
        .reactiveSpecificSurfaceAreaPerMeter = 180.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.25,
        .dryDiffuseReflectance = 0.44,
        .fractureApertureAtUnitDamageMeters = 2.0e-3,
        .fractureSpacingMeters = 1.0,
    };

    // Solid row 1: Low-permeability fine laminar sealing horizon (perched pore-fluid barrier).
    catalog.solidMaterialRows[lowPermeabilitySealSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'600.0,
        .characteristicGrainDiameterMeters = 3.0e-6,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.55,
        .percolationCollapsePorosityThreshold = 0.70,
        .residualSaturationFraction = 0.12,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.35,
        .vanGenuchtenPoreSizeExponent = 1.45,
        .uncementedTensileStrengthMegapascals = 0.04,
        .cementedTensileStrengthMegapascals = 1.6,
        .shearToTensileStrengthRatio = 1.8,
        .stressLockingScaleMegapascals = 0.45,
        .baselineRecessionRateMetersPerSecond = 5.0e-7,
        .cementationRecessionSuppressionFraction = 0.75,
        .poreSaturationRecessionAmplification = 3.5,
        .brittleDamageRecessionAmplification = 3.0,
        .reactiveSpecificSurfaceAreaPerMeter = 400.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.15,
        .dryDiffuseReflectance = 0.28,
        .fractureApertureAtUnitDamageMeters = 6.0e-4,
        .fractureSpacingMeters = 1.5,
    };

    // Solid row 2: Soluble crystalline carbonate-like matrix (Morse & Mackenzie 1990; Steefel & Lasaga 1994).
    catalog.solidMaterialRows[solubleCrystallineSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'710.0,
        .characteristicGrainDiameterMeters = 8.0e-5,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.85,
        .percolationCollapsePorosityThreshold = 0.78,
        .residualSaturationFraction = 0.04,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.2,
        .vanGenuchtenPoreSizeExponent = 2.0,
        .uncementedTensileStrengthMegapascals = 0.08,
        .cementedTensileStrengthMegapascals = 5.5,
        .shearToTensileStrengthRatio = 2.2,
        .stressLockingScaleMegapascals = 0.40,
        .baselineRecessionRateMetersPerSecond = 1.2e-7,
        .cementationRecessionSuppressionFraction = 0.88,
        .poreSaturationRecessionAmplification = 2.0,
        .brittleDamageRecessionAmplification = 3.0,
        .reactiveSpecificSurfaceAreaPerMeter = 260.0,
        .primaryReactiveSpeciesRowIndex = retrogradeSolubleSpeciesRowIndex,
        .solubleSolidMassFraction = 1.0,
        .dryDiffuseReflectance = 0.56,
        .fractureApertureAtUnitDamageMeters = 3.0e-3,
        .fractureSpacingMeters = 1.0,
    };

    // Solid row 3: Dense iron-oxide-cemented resistant caprock horizon.
    catalog.solidMaterialRows[ferruginousCementedCapSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 3'400.0,
        .characteristicGrainDiameterMeters = 1.5e-4,
        .minimumPorosityFraction = 0.02,
        .maximumPorosityFraction = 0.50,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.06,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 1.1,
        .vanGenuchtenPoreSizeExponent = 2.1,
        .uncementedTensileStrengthMegapascals = 0.30,
        .cementedTensileStrengthMegapascals = 8.5,
        .shearToTensileStrengthRatio = 2.4,
        .stressLockingScaleMegapascals = 0.22,
        .baselineRecessionRateMetersPerSecond = 4.0e-8,
        .cementationRecessionSuppressionFraction = 0.96,
        .poreSaturationRecessionAmplification = 1.2,
        .brittleDamageRecessionAmplification = 2.0,
        .reactiveSpecificSurfaceAreaPerMeter = 120.0,
        .primaryReactiveSpeciesRowIndex = ferricOxideSpeciesRowIndex,
        .solubleSolidMassFraction = 0.10,
        .dryDiffuseReflectance = 0.24,
        .fractureApertureAtUnitDamageMeters = 1.2e-3,
        .fractureSpacingMeters = 1.5,
    };

    // Solid row 4: Low-porosity fractured crystalline bedrock (Snow 1969 fracture-dominated flow).
    catalog.solidMaterialRows[fracturedCrystallineSolidRowIndex] = SolidMatrixPropertyRow{
        .solidGrainDensityKilogramsPerCubicMeter = 2'850.0,
        .characteristicGrainDiameterMeters = 2.0e-5,
        .minimumPorosityFraction = 0.01,
        .maximumPorosityFraction = 0.45,
        .percolationCollapsePorosityThreshold = 0.72,
        .residualSaturationFraction = 0.03,
        .vanGenuchtenInverseCapillaryHeadPerMeter = 0.9,
        .vanGenuchtenPoreSizeExponent = 2.0,
        .uncementedTensileStrengthMegapascals = 0.50,
        .cementedTensileStrengthMegapascals = 11.0,
        .shearToTensileStrengthRatio = 2.5,
        .stressLockingScaleMegapascals = 0.30,
        .baselineRecessionRateMetersPerSecond = 2.0e-8,
        .cementationRecessionSuppressionFraction = 0.95,
        .poreSaturationRecessionAmplification = 1.0,
        .brittleDamageRecessionAmplification = 2.5,
        .reactiveSpecificSurfaceAreaPerMeter = 60.0,
        .primaryReactiveSpeciesRowIndex = progradeSilicaSpeciesRowIndex,
        .solubleSolidMassFraction = 0.05,
        .dryDiffuseReflectance = 0.22,
        .fractureApertureAtUnitDamageMeters = 4.0e-3,
        .fractureSpacingMeters = 0.8,
    };
    catalog.activeSolidMaterialRowCount = 5U;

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
    };
    catalog.activeReactiveSoluteSpeciesCount = 4U;

    return catalog;
}

} // namespace derivean::engine::stratifiedContinuum
