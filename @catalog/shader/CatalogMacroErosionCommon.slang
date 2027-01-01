// Shared deterministic multi-flow-direction hydraulic and critical-angle thermal erosion parameters, spatial bedrock
// erodibility variation (multi-scale oblique dipping resistant bands + conjugate weak fracture corridors), and
// sampling helpers for the one-time two-level (512x512 -> 2048x2048) macro heightfield bake in @catalog.
// Builds on Musgrave, Kolb & Mace (1989), Freeman (1991), Quinn et al. (1991), Holmgren (1994), Stock & Montgomery
// (1999), Whipple & Tucker (1999), Montgomery & Dietrich (1988), Davy & Lague (2009), Braun & Willett (2013), and
// Ramsay & Huber (1987). Strictly physical-geometric parameters.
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
    const float4 sample10 = sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(1, 0), catalogMacroErosionCoarseDimension);
    const float4 sample01 = sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(0, 1), catalogMacroErosionCoarseDimension);
    const float4 sample11 = sampleErosionTexelNearest(coarseFlowTexture, baseTexel + int2(1, 1), catalogMacroErosionCoarseDimension);
    return lerp(lerp(sample00, sample10, fraction.x), lerp(sample01, sample11, fraction.x), fraction.y);
}

// Spatial bedrock heterogeneity (Stock & Montgomery 1999; Ramsay & Huber 1987): two cross-angled oblique dipping
// resistant lithologic sets (280..750 m) plus conjugate weaker fracture/shear corridors evaluated ONCE per tile cell.
float evaluateSpatialBedrockResistanceOffset(int2 texelCoordinate, uint gridDimension, float elevationMeters,
                                             uint reliefRegimeIndex) {
    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        return 0.0;
    }
    const float inverseSpan = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 clampedTexel =
        clamp(float2(texelCoordinate), float2(0.0, 0.0), float2(gridDimension - 1u, gridDimension - 1u));
    const float2 domainMeters = cacheNormalizedToDomainHorizontal(clampedTexel * inverseSpan);

    const float3 fabricSignals = evaluateObliqueBedrockFabricSignals(domainMeters, elevationMeters, 0.15, 2.0);
    const float resistantRibWeight =
        smoothstep(0.42, 0.78, saturate((fabricSignals.x * 0.62 + fabricSignals.y * 0.38) * 0.5 + 0.5));
    const float reliefActivation = smoothstep(85.0, 260.0, elevationMeters);
    const float rawOffset = (resistantRibWeight * 0.46 - fabricSignals.z * 0.30) * reliefActivation;
    return (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) ? (rawOffset * 0.60) : rawOffset;
}

float resolveCombinedRockResistance(int2 texelCoordinate, uint gridDimension, float elevationMeters, float4 maskSample,
                                    CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex) {
    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        // Hard stone walls and full caprock brows (maskSample.y) share maximum rock competency so thermal and hydraulic
        // passes never erode behind a brow or pile a raised lip onto a slab edge.
        const float slabCompetency = max(maskSample.x, maskSample.y);
        return clamp(slabCompetency * parameters.caprockResistanceWeight, 0.02, 0.99);
    }
    const float baseResistance = saturate(max(maskSample.x, maskSample.y * 0.88) * parameters.caprockResistanceWeight);
    const float bedrockOffset =
        evaluateSpatialBedrockResistanceOffset(texelCoordinate, gridDimension, elevationMeters, reliefRegimeIndex);
    return clamp(baseResistance + bedrockOffset, 0.02, 0.80);
}

float resolveThermalCriticalSlope(CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex,
                                  float centerResistance, float neighborResistance, float heightDifferenceMeters) {
    // For Regime 2, use symmetric max(centerResistance, neighborResistance) so ZERO thermal mass can ever transfer
    // across a hard caprock brow or cliff face (eliminates raised bathtub rim lips completely while conserving mass).
    // For Regimes 0 & 1, preserve strictly monotonic higher-cell resistance threshold.
    const float effectiveResistance =
        (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments)
            ? max(centerResistance, neighborResistance)
            : (heightDifferenceMeters >= 0.0 ? centerResistance : neighborResistance);
    return lerp(parameters.looseTalusSlopeThreshold, parameters.competentRockSlopeThreshold, effectiveResistance);
}

void computeErosionAndDepositionMeters(CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex,
                                       float cellSpacingMeters, float hydraulicScale, float depositionScale,
                                       float dischargeMeters, float localSlopeMagnitude, float localConcavityNormalized,
                                       float centerResistance, float arrivedSediment, float centerHeight,
                                       float lowestNeighborHeight, float highestNeighborHeight,
                                       out float erodedMetersOut, out float depositedMetersOut) {
    const float slopeErosionGate =
        smoothstep(parameters.erosionSlopeGateLow, parameters.erosionSlopeGateHigh, localSlopeMagnitude);
    const float uphillWallSlope = max(highestNeighborHeight - centerHeight, 0.0) / max(cellSpacingMeters, 1.0);
    const bool isSteppedBlockRegime = (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments);
    const float concavityErosionGuard =
        isSteppedBlockRegime
            ? ((1.0 - smoothstep(0.008, 0.055, localConcavityNormalized)) *
               (1.0 - smoothstep(0.004, 0.036, -localConcavityNormalized)) *
               (1.0 - smoothstep(0.46, 0.88, uphillWallSlope)) *
               (1.0 - smoothstep(0.26, 0.58, centerResistance)) * smoothstep(78.0, 148.0, centerHeight) *
               (1.0 - smoothstep(0.68, 0.96, localSlopeMagnitude)))
            : (1.0 - smoothstep(0.055, 0.18, localConcavityNormalized));
    const bool isDendriticRegime = (reliefRegimeIndex == reliefRegimeDendriticCrestMassif);
    const bool isUplandRegime = (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif);
    const float channelizationGate = isDendriticRegime
                                         ? lerp(0.05, 1.0, smoothstep(0.22, 0.95, dischargeMeters))
                                         : (isUplandRegime ? lerp(0.04, 1.0, smoothstep(0.30, 1.10, dischargeMeters)) : 1.0);
    const float lowerFlankCalmFactor =
        (isDendriticRegime || isUplandRegime) ? lerp(0.84, 1.0, smoothstep(140.0, 520.0, centerHeight)) : 1.0;
    const float erodibilityExponent = isDendriticRegime ? 1.60 : (isUplandRegime ? 1.30 : 1.0);
    const float erodibilityFactor = pow(saturate(1.0 - centerResistance), erodibilityExponent);
    const float streamPowerMeters = parameters.incisionCoefficient * hydraulicScale * channelizationGate *
                                    lowerFlankCalmFactor *
                                    pow(max(dischargeMeters, 0.0), parameters.dischargeExponent) *
                                    pow(max(localSlopeMagnitude, 0.01), parameters.slopeExponent);
    const float transportCapacityMeters = parameters.transportCapacityCoefficient * hydraulicScale *
                                          pow(max(dischargeMeters, 0.0), 0.78) *
                                          pow(max(localSlopeMagnitude, 0.01), 1.42);
    erodedMetersOut = 0.0;
    depositedMetersOut = 0.0;
    if (transportCapacityMeters > arrivedSediment && concavityErosionGuard > 0.01) {
        const float loadSuppression =
            1.0 - 0.45 * saturate(arrivedSediment / max(transportCapacityMeters, 1.0e-4));
        const float rawErosion =
            streamPowerMeters * erodibilityFactor * slopeErosionGate * concavityErosionGuard * loadSuppression;
        erodedMetersOut = min(rawErosion, min(parameters.maximumStepErosionMeters * hydraulicScale,
                                              max(centerHeight - lowestNeighborHeight, 0.0) * 0.45));
    } else {
        const bool usesSoftFanProfile = isDendriticRegime || isUplandRegime;
        const float toeDepositionBoost =
            1.0 + smoothstep(0.015, 0.11, localConcavityNormalized) * (usesSoftFanProfile ? 0.35 : 0.55);
        const float steppedBlockDepositionGuard =
            isSteppedBlockRegime
                ? ((1.0 - smoothstep(0.24, 0.55, centerResistance)) * smoothstep(0.10, 0.24, localSlopeMagnitude) *
                   (1.0 - smoothstep(0.004, 0.030, -localConcavityNormalized)))
                : 1.0;
        const float fanSlopeGate = usesSoftFanProfile ? (1.0 - smoothstep(0.04, 0.44, localSlopeMagnitude))
                                                      : (1.0 - smoothstep(0.16, 0.42, localSlopeMagnitude));
        const float rawDeposition = parameters.depositionRateCoefficient * depositionScale * fanSlopeGate *
                                    steppedBlockDepositionGuard * toeDepositionBoost *
                                    max(arrivedSediment - transportCapacityMeters * 0.65, 0.0);
        depositedMetersOut =
            min(arrivedSediment, min(rawDeposition, max(highestNeighborHeight - centerHeight, 0.0) * 0.42 + 0.38));
    }
}
