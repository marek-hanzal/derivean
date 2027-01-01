// Shared per-regime hydraulic-thermal erosion uniforms and parameter presets for the one-time two-level
// (512x512 -> 2048x2048) macro heightfield bake in @catalog. Split from CatalogMacroErosionCommon.slang so every
// Slang unit stays strictly <= 250 lines with one clear responsibility. Strictly physical-geometric parameters.
#pragma once

#include "CatalogMacroLandscapeTypes.slang"

static const uint catalogMacroErosionCoarseDimension = 512u;

// Matches C++ CatalogMacroErosionUniforms (32 bytes, 2 x 16B std140).
struct CatalogMacroErosionUniforms {
    uint4 passModeDimensionRegimeAndIteration;
    float4 cellSpacingAndRateScales;
};

struct CatalogMacroRegimeErosionParameters {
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
};

CatalogMacroRegimeErosionParameters resolveRegimeErosionParameters(uint reliefRegimeIndex, uint gridDimension) {
    CatalogMacroRegimeErosionParameters parameters;
    const float resolutionScale = float(catalogMacroErosionCoarseDimension) / max(float(gridDimension), 1.0);
    // Gentle -15% fine-pass dial-back keeps approved Regime 0 & 1 macro shapes intact while calming lower flanks.
    const float fineHeightScale = lerp(0.185, 1.0, saturate((resolutionScale - 0.25) / 0.75));

    if (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) {
        // Regime 1: Stocky broad upland massif — soft winding Y-branching valleys with gentler -13% fine erosion.
        parameters.rainfallMeters = 0.145 * lerp(0.16, 1.0, fineHeightScale);
        parameters.evaporationFraction = 0.010;
        parameters.freeSurfaceWaterFactor = 0.36;
        parameters.channelConvergenceExponent = lerp(2.85, 4.25, fineHeightScale);
        parameters.dischargeExponent = 0.78;
        parameters.slopeExponent = 0.94;
        parameters.incisionCoefficient = 1.78 * fineHeightScale;
        parameters.transportCapacityCoefficient = 2.98 * fineHeightScale;
        parameters.depositionRateCoefficient = 0.34;
        parameters.sedimentYieldFraction = 0.26;
        parameters.maximumStepErosionMeters = 2.25 * fineHeightScale;
        parameters.looseTalusSlopeThreshold = 0.56;
        parameters.competentRockSlopeThreshold = 1.06;
        parameters.thermalRelaxationRate = 0.030;
        parameters.erosionSlopeGateLow = 0.12;
        parameters.erosionSlopeGateHigh = 0.33;
        parameters.caprockResistanceWeight = 0.24;
        return parameters;
    }

    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        // Regime 2: Hard water-resistant stepped stone slabs — strictly talus-only gentle erosion leaving flat-tilted
        // benches, convex caprock brows, sheer walls, and the flat plain 100% crisp (zero rim lift, zero wet-clay mud).
        parameters.rainfallMeters = 0.032 * lerp(0.28, 1.0, fineHeightScale);
        parameters.evaporationFraction = 0.026;
        parameters.freeSurfaceWaterFactor = 0.28;
        parameters.channelConvergenceExponent = 2.40;
        parameters.dischargeExponent = 0.62;
        parameters.slopeExponent = 1.08;
        parameters.incisionCoefficient = 0.20 * fineHeightScale;
        parameters.transportCapacityCoefficient = 0.85 * fineHeightScale;
        parameters.depositionRateCoefficient = 0.18;
        parameters.sedimentYieldFraction = 0.30;
        parameters.maximumStepErosionMeters = 0.42 * fineHeightScale;
        parameters.looseTalusSlopeThreshold = 0.72;
        parameters.competentRockSlopeThreshold = 32.0;
        parameters.thermalRelaxationRate = 0.006;
        parameters.erosionSlopeGateLow = 0.34;
        parameters.erosionSlopeGateHigh = 0.56;
        parameters.caprockResistanceWeight = 0.99;
        return parameters;
    }

    if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) {
        // Regime 3: Clean moderate radial-barranco hydraulic-thermal erosion (~62% coarse / calmer fine pass) deepening
        // & branching outer radial barrancos and sweeping ring-plain fans without fine crinkle fuzz, while keeping the
        // craggy caldera rim, buttressed inner headwalls, inner cone, parasitic flank craters, and flow aprons crisp.
        const float calderaFineScale = lerp(0.115, 1.0, saturate((resolutionScale - 0.25) / 0.75));
        parameters.rainfallMeters = 0.112 * lerp(0.12, 1.0, calderaFineScale);
        parameters.evaporationFraction = 0.012;
        parameters.freeSurfaceWaterFactor = 0.36;
        parameters.channelConvergenceExponent = lerp(3.05, 4.35, calderaFineScale);
        parameters.dischargeExponent = 0.80;
        parameters.slopeExponent = 0.94;
        parameters.incisionCoefficient = 1.62 * calderaFineScale;
        parameters.transportCapacityCoefficient = 2.68 * calderaFineScale;
        parameters.depositionRateCoefficient = 0.34;
        parameters.sedimentYieldFraction = 0.26;
        parameters.maximumStepErosionMeters = 2.05 * calderaFineScale;
        parameters.looseTalusSlopeThreshold = 0.65;
        parameters.competentRockSlopeThreshold = 6.50;
        parameters.thermalRelaxationRate = 0.020;
        parameters.erosionSlopeGateLow = 0.10;
        parameters.erosionSlopeGateHigh = 0.30;
        parameters.caprockResistanceWeight = 0.98;
        return parameters;
    }

    // Regime 0: Massive dendritic crest massif — approved Y-branching stream capture with gentle -13% erosion dial-back.
    parameters.rainfallMeters = 0.165 * lerp(0.15, 1.0, fineHeightScale);
    parameters.evaporationFraction = 0.008;
    parameters.freeSurfaceWaterFactor = 0.40;
    parameters.channelConvergenceExponent = lerp(3.40, 4.95, fineHeightScale);
    parameters.dischargeExponent = 0.86;
    parameters.slopeExponent = 0.94;
    parameters.incisionCoefficient = 2.58 * fineHeightScale;
    parameters.transportCapacityCoefficient = 3.78 * fineHeightScale;
    parameters.depositionRateCoefficient = 0.30;
    parameters.sedimentYieldFraction = 0.25;
    parameters.maximumStepErosionMeters = 3.30 * fineHeightScale;
    parameters.looseTalusSlopeThreshold = 0.76;
    parameters.competentRockSlopeThreshold = 1.78;
    parameters.thermalRelaxationRate = 0.024;
    parameters.erosionSlopeGateLow = 0.12;
    parameters.erosionSlopeGateHigh = 0.34;
    parameters.caprockResistanceWeight = 0.28;
    return parameters;
}
