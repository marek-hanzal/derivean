// Resolved parameter block for MesoHydraulicAndThermal.comp.slang supporting BOTH 100% data-driven MesoEvolutionRecipe
// parameters (preserveExistingRegimeMode == 0) AND exact zero-regression preservation of relief sculpture regimes 0..3
// (preserveExistingRegimeMode == 1..4). Strictly physical-geometric names, strictly <= 250 lines.
#pragma once

#include "meso-evolution/MesoEvolutionTypes.slang"

struct MesoHydraulicResolvedParameters {
    float rainfallMeters;
    float evaporationFraction;
    float freeSurfaceWaterFactor;
    float channelConvergenceExponent;
    float dischargeExponent;
    float slopeExponent;
    float incisionCoefficient;
    float transportCapacityCoefficient;
    float depositionRateCoefficient;
    float sedimentYieldFraction;
    float maximumStepErosionMeters;
    float looseTalusSlopeThreshold;
    float competentRockSlopeThreshold;
    float thermalRelaxationRate;
    float erosionSlopeGateLow;
    float erosionSlopeGateHigh;
    float caprockResistanceWeight;
    float valleyFlatteningFactor;
    float channelBaseLevelMeters;
    float screeDepositionGain;
};

MesoHydraulicResolvedParameters resolveMesoHydraulicParameters(MesoHydraulicThermalUniforms uniforms,
                                                               uint gridDimension) {
    MesoHydraulicResolvedParameters parameters;
    const uint preserveMode = uniforms.passModeDimensionRegimeAndIteration.z;
    const float resolutionScale = float(mesoEvolutionCoarseDimension) / max(float(gridDimension), 1.0);
    const float standardFineScale = lerp(0.185, 1.0, saturate((resolutionScale - 0.25) / 0.75));

    if (preserveMode == mesoHydraulicModeDiffusiveUpland) {
        parameters.rainfallMeters = 0.145 * lerp(0.16, 1.0, standardFineScale);
        parameters.evaporationFraction = 0.010;
        parameters.freeSurfaceWaterFactor = 0.36;
        parameters.channelConvergenceExponent = lerp(2.85, 4.25, standardFineScale);
        parameters.dischargeExponent = 0.78;
        parameters.slopeExponent = 0.94;
        parameters.incisionCoefficient = 1.78 * standardFineScale;
        parameters.transportCapacityCoefficient = 2.98 * standardFineScale;
        parameters.depositionRateCoefficient = 0.34;
        parameters.sedimentYieldFraction = 0.26;
        parameters.maximumStepErosionMeters = 2.25 * standardFineScale;
        parameters.looseTalusSlopeThreshold = 0.56;
        parameters.competentRockSlopeThreshold = 1.06;
        parameters.thermalRelaxationRate = 0.030;
        parameters.erosionSlopeGateLow = 0.12;
        parameters.erosionSlopeGateHigh = 0.33;
        parameters.caprockResistanceWeight = 0.24;
        parameters.valleyFlatteningFactor = 0.0;
        parameters.channelBaseLevelMeters = 0.0;
        parameters.screeDepositionGain = 0.35;
        return parameters;
    }

    if (preserveMode == mesoHydraulicModeSteppedBlock) {
        parameters.rainfallMeters = 0.032 * lerp(0.28, 1.0, standardFineScale);
        parameters.evaporationFraction = 0.026;
        parameters.freeSurfaceWaterFactor = 0.28;
        parameters.channelConvergenceExponent = 2.40;
        parameters.dischargeExponent = 0.62;
        parameters.slopeExponent = 1.08;
        parameters.incisionCoefficient = 0.20 * standardFineScale;
        parameters.transportCapacityCoefficient = 0.85 * standardFineScale;
        parameters.depositionRateCoefficient = 0.18;
        parameters.sedimentYieldFraction = 0.30;
        parameters.maximumStepErosionMeters = 0.42 * standardFineScale;
        parameters.looseTalusSlopeThreshold = 0.72;
        parameters.competentRockSlopeThreshold = 32.0;
        parameters.thermalRelaxationRate = 0.006;
        parameters.erosionSlopeGateLow = 0.34;
        parameters.erosionSlopeGateHigh = 0.56;
        parameters.caprockResistanceWeight = 0.99;
        parameters.valleyFlatteningFactor = 0.0;
        parameters.channelBaseLevelMeters = 0.0;
        parameters.screeDepositionGain = 0.25;
        return parameters;
    }

    if (preserveMode == mesoHydraulicModeConcentricRimCone) {
        const float rimConeFineScale = lerp(0.115, 1.0, saturate((resolutionScale - 0.25) / 0.75));
        parameters.rainfallMeters = 0.112 * lerp(0.12, 1.0, rimConeFineScale);
        parameters.evaporationFraction = 0.012;
        parameters.freeSurfaceWaterFactor = 0.36;
        parameters.channelConvergenceExponent = lerp(3.05, 4.35, rimConeFineScale);
        parameters.dischargeExponent = 0.80;
        parameters.slopeExponent = 0.94;
        parameters.incisionCoefficient = 1.62 * rimConeFineScale;
        parameters.transportCapacityCoefficient = 2.68 * rimConeFineScale;
        parameters.depositionRateCoefficient = 0.34;
        parameters.sedimentYieldFraction = 0.26;
        parameters.maximumStepErosionMeters = 2.05 * rimConeFineScale;
        parameters.looseTalusSlopeThreshold = 0.65;
        parameters.competentRockSlopeThreshold = 6.50;
        parameters.thermalRelaxationRate = 0.020;
        parameters.erosionSlopeGateLow = 0.10;
        parameters.erosionSlopeGateHigh = 0.30;
        parameters.caprockResistanceWeight = 0.98;
        parameters.valleyFlatteningFactor = 0.0;
        parameters.channelBaseLevelMeters = 0.0;
        parameters.screeDepositionGain = 0.35;
        return parameters;
    }

    if (preserveMode == mesoHydraulicModeDendriticCrest) {
        parameters.rainfallMeters = 0.165 * lerp(0.15, 1.0, standardFineScale);
        parameters.evaporationFraction = 0.008;
        parameters.freeSurfaceWaterFactor = 0.40;
        parameters.channelConvergenceExponent = lerp(3.40, 4.95, standardFineScale);
        parameters.dischargeExponent = 0.86;
        parameters.slopeExponent = 0.94;
        parameters.incisionCoefficient = 2.58 * standardFineScale;
        parameters.transportCapacityCoefficient = 3.78 * standardFineScale;
        parameters.depositionRateCoefficient = 0.30;
        parameters.sedimentYieldFraction = 0.25;
        parameters.maximumStepErosionMeters = 3.30 * standardFineScale;
        parameters.looseTalusSlopeThreshold = 0.76;
        parameters.competentRockSlopeThreshold = 1.78;
        parameters.thermalRelaxationRate = 0.024;
        parameters.erosionSlopeGateLow = 0.12;
        parameters.erosionSlopeGateHigh = 0.34;
        parameters.caprockResistanceWeight = 0.28;
        parameters.valleyFlatteningFactor = 0.0;
        parameters.channelBaseLevelMeters = 0.0;
        parameters.screeDepositionGain = 0.35;
        return parameters;
    }

    // General 100% data-driven recipe mode (preserveMode == 0).
    const float recipeFineScale =
        lerp(max(uniforms.hydraulicChannelAndLimits.w, 0.05), 1.0, saturate((resolutionScale - 0.25) / 0.75));
    parameters.rainfallMeters = uniforms.hydraulicRatesAndDeposition.x * lerp(0.18, 1.0, recipeFineScale);
    parameters.evaporationFraction = 0.007;
    parameters.freeSurfaceWaterFactor = 0.44;
    parameters.channelConvergenceExponent = lerp(2.75, 4.10, recipeFineScale);
    parameters.dischargeExponent = 0.82;
    parameters.slopeExponent = 0.92;
    parameters.incisionCoefficient = uniforms.hydraulicRatesAndDeposition.y * recipeFineScale;
    parameters.transportCapacityCoefficient = uniforms.hydraulicRatesAndDeposition.z * recipeFineScale;
    parameters.depositionRateCoefficient = uniforms.hydraulicRatesAndDeposition.w;
    parameters.sedimentYieldFraction = 0.48;
    parameters.maximumStepErosionMeters = uniforms.hydraulicChannelAndLimits.z * recipeFineScale;
    parameters.looseTalusSlopeThreshold = max(uniforms.thermalParameters.x, 0.25);
    parameters.competentRockSlopeThreshold = max(uniforms.thermalParameters.z, parameters.looseTalusSlopeThreshold);
    parameters.thermalRelaxationRate = uniforms.thermalParameters.y;
    parameters.erosionSlopeGateLow = uniforms.hydraulicSlopeGatesAndWaterGrade.x;
    parameters.erosionSlopeGateHigh = max(uniforms.hydraulicSlopeGatesAndWaterGrade.y, parameters.erosionSlopeGateLow + 0.02);
    parameters.caprockResistanceWeight = 1.0;
    parameters.valleyFlatteningFactor = saturate(uniforms.hydraulicChannelAndLimits.x);
    parameters.channelBaseLevelMeters = uniforms.hydraulicChannelAndLimits.y;
    parameters.screeDepositionGain = max(uniforms.thermalParameters.w, 0.05);
    return parameters;
}
