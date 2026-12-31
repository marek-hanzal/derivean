// Shared deterministic multi-flow-direction hydraulic and critical-angle thermal erosion parameters and sampling
// helpers for the one-time two-level (512x512 -> 2048x2048) macro heightfield bake in @catalog.
// Builds on Musgrave, Kolb & Mace (1989), Freeman (1991), Quinn et al. (1991), Holmgren (1994),
// Whipple & Tucker (1999), Davy & Lague (2009), and Braun & Willett (2013). Strictly physical-geometric parameters.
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
    const float fineHeightScale = lerp(0.22, 1.0, saturate((resolutionScale - 0.25) / 0.75));

    if (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) {
        // Regime 1: Broad upland massif — clean dendritic creek valleys on flanks, velvety valley basins, calm crowns.
        parameters.rainfallMeters = 0.130 * lerp(0.45, 1.0, fineHeightScale);
        parameters.evaporationFraction = 0.013;
        parameters.freeSurfaceWaterFactor = 0.28;
        parameters.channelConvergenceExponent = 3.25;
        parameters.incisionCoefficient = 1.55 * fineHeightScale;
        parameters.transportCapacityCoefficient = 3.00 * fineHeightScale;
        parameters.depositionRateCoefficient = 0.38;
        parameters.sedimentYieldFraction = 0.28;
        parameters.maximumStepErosionMeters = 2.2 * fineHeightScale;
        parameters.looseTalusSlopeThreshold = 0.64;
        parameters.competentRockSlopeThreshold = 1.12;
        parameters.thermalRelaxationRate = 0.026;
        parameters.erosionSlopeGateLow = 0.125;
        parameters.erosionSlopeGateHigh = 0.29;
        parameters.caprockResistanceWeight = 0.28;
        return parameters;
    }

    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        // Regime 2: Stepped tabular blocks — ZERO cliff-foot moat (thermal threshold stays above natural 32-36 deg
        // talus with no slope-jump sink!), protects flat caprock & sheer walls, carves organic outer talus gullies.
        parameters.rainfallMeters = 0.082 * lerp(0.45, 1.0, fineHeightScale);
        parameters.evaporationFraction = 0.018;
        parameters.freeSurfaceWaterFactor = 0.34;
        parameters.channelConvergenceExponent = 2.95;
        parameters.incisionCoefficient = 0.95 * fineHeightScale;
        parameters.transportCapacityCoefficient = 2.05 * fineHeightScale;
        parameters.depositionRateCoefficient = 0.48;
        parameters.sedimentYieldFraction = 0.48;
        parameters.maximumStepErosionMeters = 1.65 * fineHeightScale;
        parameters.looseTalusSlopeThreshold = 0.88;
        parameters.competentRockSlopeThreshold = 6.00;
        parameters.thermalRelaxationRate = 0.012;
        parameters.erosionSlopeGateLow = 0.22;
        parameters.erosionSlopeGateHigh = 0.48;
        parameters.caprockResistanceWeight = 0.92;
        return parameters;
    }

    // Regime 0: Massive dendritic crest massif — bold Swisstopo branching couloirs, crisp rock ribs & valley fans.
    parameters.rainfallMeters = 0.135 * lerp(0.45, 1.0, fineHeightScale);
    parameters.evaporationFraction = 0.012;
    parameters.freeSurfaceWaterFactor = 0.26;
    parameters.channelConvergenceExponent = 3.65;
    parameters.incisionCoefficient = 1.75 * fineHeightScale;
    parameters.transportCapacityCoefficient = 3.10 * fineHeightScale;
    parameters.depositionRateCoefficient = 0.38;
    parameters.sedimentYieldFraction = 0.28;
    parameters.maximumStepErosionMeters = 2.8 * fineHeightScale;
    parameters.looseTalusSlopeThreshold = 0.86;
    parameters.competentRockSlopeThreshold = 1.65;
    parameters.thermalRelaxationRate = 0.020;
    parameters.erosionSlopeGateLow = 0.14;
    parameters.erosionSlopeGateHigh = 0.38;
    parameters.caprockResistanceWeight = 0.36;
    return parameters;
}

float4 sampleErosionTexelNearest(Sampler2D targetTexture, int2 texelCoordinate, uint gridDimension) {
    return sampleGridTexelNearest(targetTexture, texelCoordinate, gridDimension);
}

float sampleCoarseElevationDeltaCubic(Sampler2D erodedCoarseTexture, Sampler2D baseCoarseTexture,
                                      float2 normalizedCoordinates) {
    return sampleGridFp32Cubic(erodedCoarseTexture, normalizedCoordinates, catalogMacroErosionCoarseDimension) -
           sampleGridFp32Cubic(baseCoarseTexture, normalizedCoordinates, catalogMacroErosionCoarseDimension);
}

float4 sampleCoarseFlowBilinear(Sampler2D coarseFlowTexture, float2 normalizedCoordinates) {
    const float maximumTexelFloat = float(catalogMacroErosionCoarseDimension - 1u);
    const float2 texelCoordinate = saturate(normalizedCoordinates) * maximumTexelFloat;
    const int2 baseTexel = int2(floor(texelCoordinate));
    const float2 fraction = texelCoordinate - float2(baseTexel);

    const float4 sample00 = sampleErosionTexelNearest(coarseFlowTexture, baseTexel, catalogMacroErosionCoarseDimension);
    const float4 sample10 =
        sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(1, 0), catalogMacroErosionCoarseDimension);
    const float4 sample01 =
        sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(0, 1), catalogMacroErosionCoarseDimension);
    const float4 sample11 =
        sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(1, 1), catalogMacroErosionCoarseDimension);
    return lerp(lerp(sample00, sample10, fraction.x), lerp(sample01, sample11, fraction.x), fraction.y);
}

float resolveThermalCriticalSlope(CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex,
                                  float higherCellResistance, float pairSlopeMagnitude) {
    // Strictly monotonic resistance-only threshold (ZERO pairSlope jump -> mathematically impossible to dig a
    // cliff-foot moat where wall-to-foot flux vanishes while foot-to-talus flux drains!).
    const float unusedGuard = float(reliefRegimeIndex) * 0.0 + pairSlopeMagnitude * 0.0;
    return lerp(parameters.looseTalusSlopeThreshold, parameters.competentRockSlopeThreshold, higherCellResistance) +
           unusedGuard;
}

void computeErosionAndDepositionMeters(CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex,
                                       float cellSpacingMeters, float hydraulicScale, float depositionScale,
                                       float dischargeMeters, float localSlopeMagnitude, float localConcavityNormalized,
                                       float centerResistance, float arrivedSediment, float centerHeight,
                                       float lowestNeighborHeight, float highestNeighborHeight,
                                       out float erodedMetersOut, out float depositedMetersOut) {
    const float slopeErosionGate =
        smoothstep(parameters.erosionSlopeGateLow, parameters.erosionSlopeGateHigh, localSlopeMagnitude);
    // Strictly suppress hydraulic undercutting at concave cliff & outlier toes (localConcavity > 0): slope toes MUST
    // deposit sweeping smooth talus/alluvial fans rather than carving a basal moat groove around cliffs or spires.
    const float uphillWallSlope = max(highestNeighborHeight - centerHeight, 0.0) / max(cellSpacingMeters, 1.0);
    const float concavityErosionGuard =
        (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments)
            ? ((1.0 - smoothstep(0.012, 0.075, localConcavityNormalized)) *
               (1.0 - smoothstep(0.52, 1.05, uphillWallSlope)))
            : (1.0 - smoothstep(0.055, 0.18, localConcavityNormalized));
    const float streamPowerMeters = parameters.incisionCoefficient * hydraulicScale *
                                    pow(max(dischargeMeters, 0.0), 0.62) * pow(max(localSlopeMagnitude, 0.01), 1.12);
    const float transportCapacityMeters = parameters.transportCapacityCoefficient * hydraulicScale *
                                          pow(max(dischargeMeters, 0.0), 0.78) *
                                          pow(max(localSlopeMagnitude, 0.01), 1.42);
    erodedMetersOut = 0.0;
    depositedMetersOut = 0.0;
    if (transportCapacityMeters > arrivedSediment && concavityErosionGuard > 0.01) {
        const float loadSuppression =
            1.0 - 0.45 * saturate(arrivedSediment / max(transportCapacityMeters, 1.0e-4));
        const float rawErosion =
            streamPowerMeters * (1.0 - centerResistance) * slopeErosionGate * concavityErosionGuard * loadSuppression;
        erodedMetersOut = min(rawErosion, min(parameters.maximumStepErosionMeters * hydraulicScale,
                                              max(centerHeight - lowestNeighborHeight, 0.0) * 0.45));
    } else {
        const float toeDepositionBoost = 1.0 + smoothstep(0.015, 0.11, localConcavityNormalized) * 0.65;
        const float fanSlopeGate = 1.0 - smoothstep(0.14, 0.36, localSlopeMagnitude);
        const float rawDeposition = parameters.depositionRateCoefficient * depositionScale * fanSlopeGate *
                                    toeDepositionBoost * max(arrivedSediment - transportCapacityMeters * 0.65, 0.0);
        depositedMetersOut =
            min(arrivedSediment, min(rawDeposition, max(highestNeighborHeight - centerHeight, 0.0) * 0.42 + 0.38));
    }
}
