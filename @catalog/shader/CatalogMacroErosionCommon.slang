// Shared deterministic multi-flow-direction hydraulic and critical-angle thermal erosion sampling, spatial bedrock
// resistance, thermal slope thresholds, and stream-power incision/deposition laws for the two-level (512 -> 2048)
// macro heightfield bake in @catalog. Builds on Musgrave, Kolb & Mace (1989), Freeman (1991), Quinn et al. (1991),
// Holmgren (1994), Stock & Montgomery (1999), Whipple & Tucker (1999), Montgomery & Dietrich (1988), Davy & Lague
// (2009), Braun & Willett (2013), and Ramsay & Huber (1987). Strictly physical-geometric parameters.
#pragma once

#include "CatalogMacroErosionParameters.slang"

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
    if (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) {
        return rawOffset * 0.60;
    }
    if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) {
        return rawOffset * 0.42;
    }
    return rawOffset;
}

float resolveCombinedRockResistance(int2 texelCoordinate, uint gridDimension, float elevationMeters, float4 maskSample,
                                    CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex) {
    if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        // Hard stone walls and full caprock brows (maskSample.y) share maximum rock competency so thermal and hydraulic
        // passes never erode behind a brow or pile a raised lip onto a slab edge.
        const float slabCompetency = max(maskSample.x, maskSample.y);
        return clamp(slabCompetency * parameters.caprockResistanceWeight, 0.02, 0.99);
    }
    if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) {
        // Protect crisp caldera rim brow, craggy inner collapse headwall, resurgent & flank vents, and viscous flow
        // lobes (maskSample.y) at full competency while keeping radial barranco corridors (maskSample.z) erodible.
        const float structuralShield =
            saturate(maskSample.y * parameters.caprockResistanceWeight + maskSample.x * 0.20 - maskSample.z * 0.18);
        const float bedrockOffset =
            evaluateSpatialBedrockResistanceOffset(texelCoordinate, gridDimension, elevationMeters, reliefRegimeIndex) *
            (1.0 - saturate(maskSample.y * 1.25));
        return clamp(structuralShield + bedrockOffset, 0.02, 0.99);
    }
    const float baseResistance = saturate(max(maskSample.x, maskSample.y * 0.88) * parameters.caprockResistanceWeight);
    const float bedrockOffset =
        evaluateSpatialBedrockResistanceOffset(texelCoordinate, gridDimension, elevationMeters, reliefRegimeIndex);
    return clamp(baseResistance + bedrockOffset, 0.02, 0.80);
}

float resolveThermalCriticalSlope(CatalogMacroRegimeErosionParameters parameters, uint reliefRegimeIndex,
                                  float centerResistance, float neighborResistance, float heightDifferenceMeters) {
    // For Regimes 2 & 3, use symmetric max(centerResistance, neighborResistance) so ZERO thermal mass can ever transfer
    // across a hard caprock brow, caldera rim crest, or viscous flow snout (eliminates bathtub lips while conserving
    // mass). For Regimes 0 & 1, preserve strictly monotonic higher-cell resistance threshold.
    const bool usesSymmetricShield = (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) ||
                                     (reliefRegimeIndex == reliefRegimeCalderaConeMassif);
    const float effectiveResistance =
        usesSymmetricShield ? max(centerResistance, neighborResistance)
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
    const bool isDendriticRegime = (reliefRegimeIndex == reliefRegimeDendriticCrestMassif);
    const bool isUplandRegime = (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif);
    const bool isCalderaConeRegime = (reliefRegimeIndex == reliefRegimeCalderaConeMassif);

    const float calderaRimConvexGuard =
        (1.0 - smoothstep(0.010, 0.048, -localConcavityNormalized) * smoothstep(0.35, 0.72, centerResistance)) *
        (1.0 - smoothstep(0.84, 0.96, centerResistance));
    const float concavityErosionGuard =
        isSteppedBlockRegime
            ? ((1.0 - smoothstep(0.008, 0.055, localConcavityNormalized)) *
               (1.0 - smoothstep(0.004, 0.036, -localConcavityNormalized)) *
               (1.0 - smoothstep(0.46, 0.88, uphillWallSlope)) *
               (1.0 - smoothstep(0.26, 0.58, centerResistance)) * smoothstep(78.0, 148.0, centerHeight) *
               (1.0 - smoothstep(0.68, 0.96, localSlopeMagnitude)))
            : ((1.0 - smoothstep(0.055, 0.18, localConcavityNormalized)) *
               (isCalderaConeRegime ? calderaRimConvexGuard : 1.0));
    const float channelizationGate =
        isDendriticRegime
            ? lerp(0.05, 1.0, smoothstep(0.22, 0.95, dischargeMeters))
            : (isUplandRegime
                   ? lerp(0.04, 1.0, smoothstep(0.30, 1.10, dischargeMeters))
                   : (isCalderaConeRegime ? lerp(0.06, 1.0, smoothstep(0.24, 0.95, dischargeMeters)) : 1.0));
    const float lowerFlankCalmFactor =
        (isDendriticRegime || isUplandRegime)
            ? lerp(0.84, 1.0, smoothstep(140.0, 520.0, centerHeight))
            : (isCalderaConeRegime ? lerp(0.86, 1.0, smoothstep(130.0, 480.0, centerHeight)) : 1.0);
    const float erodibilityExponent =
        isDendriticRegime ? 1.60 : (isUplandRegime ? 1.30 : (isCalderaConeRegime ? 2.15 : 1.0));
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
        const bool usesSoftFanProfile = isDendriticRegime || isUplandRegime || isCalderaConeRegime;
        const float toeDepositionBoost =
            1.0 + smoothstep(0.015, 0.11, localConcavityNormalized) * (usesSoftFanProfile ? 0.35 : 0.55);
        const float regimeDepositionGuard =
            isSteppedBlockRegime
                ? ((1.0 - smoothstep(0.24, 0.55, centerResistance)) * smoothstep(0.10, 0.24, localSlopeMagnitude) *
                   (1.0 - smoothstep(0.004, 0.030, -localConcavityNormalized)))
                : (isCalderaConeRegime
                       ? ((1.0 - smoothstep(0.45, 0.80, centerResistance)) *
                          (1.0 - smoothstep(0.010, 0.045, -localConcavityNormalized)))
                       : 1.0);
        const float fanSlopeGate = usesSoftFanProfile ? (1.0 - smoothstep(0.04, 0.44, localSlopeMagnitude))
                                                      : (1.0 - smoothstep(0.16, 0.42, localSlopeMagnitude));
        const float rawDeposition = parameters.depositionRateCoefficient * depositionScale * fanSlopeGate *
                                    regimeDepositionGuard * toeDepositionBoost *
                                    max(arrivedSediment - transportCapacityMeters * 0.65, 0.0);
        depositedMetersOut =
            min(arrivedSediment, min(rawDeposition, max(highestNeighborHeight - centerHeight, 0.0) * 0.42 + 0.38));
    }
}
