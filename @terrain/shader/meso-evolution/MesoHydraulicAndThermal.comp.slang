// Cohesive Operator 3 (HydraulicErosionAndAlluvialPass, Modes 0/1/2) & Operator 4 (ThermalTalusPass, Modes 1/3)
// compute pass (294 lines): deterministic synchronous ping-pong 8-neighbor Holmgren/Quinn slope-adaptive MFD hydraulic
// incision + alluvial deposition + per-cell operator-weight modulation + critical-angle thermal talus relaxation in
// 16x16 groupshared tiles (zero atomics, zero abbreviations).

#include "meso-evolution/MesoHydraulicStages.slang"

#ifdef DERIVEAN_DXIL
Sampler2D sourceElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D sourceFlowTexture : register(t1, space0) : register(s1, space0);
Sampler2D referenceElevationTexture : register(t2, space0) : register(s2, space0);
Sampler2D sourceSeedMasksTexture : register(t3, space0) : register(s3, space0);
Sampler2D sourceSurfaceMaterialTexture : register(t4, space0) : register(s4, space0);
Sampler2D operatorWeightsATexture : register(t5, space0) : register(s5, space0);
Sampler2D operatorWeightsBTexture : register(t6, space0) : register(s6, space0);
Sampler2D operatorWeightsCTexture : register(t7, space0) : register(s7, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationFlowTexture : register(u1, space1);
WTexture2D<float4> destinationSeedMasksTexture : register(u2, space1);
WTexture2D<float4> destinationSurfaceMaterialTexture : register(u3, space1);
ConstantBuffer<MesoHydraulicThermalUniforms> hydraulicUniforms : register(b0, space2);
#else
ConstantBuffer<MesoHydraulicThermalUniforms> hydraulicUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceFlowTexture;
Sampler2D referenceElevationTexture;
Sampler2D sourceSeedMasksTexture;
Sampler2D sourceSurfaceMaterialTexture;
Sampler2D operatorWeightsATexture;
Sampler2D operatorWeightsBTexture;
Sampler2D operatorWeightsCTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationFlowTexture;
WTexture2D<float4> destinationSeedMasksTexture;
WTexture2D<float4> destinationSurfaceMaterialTexture;
#endif

groupshared float tileElevationMeters[400];
groupshared float tileWaterDepthMeters[400];
groupshared float tileSedimentDepthMeters[400];
groupshared float tileRockResistance[400];
groupshared float tileOutflowWeightSum[324];
groupshared float tileOutflowWaterMeters[324];
groupshared float tileOutflowSedimentMeters[324];
groupshared float tileConvergenceExponent[324];

uint resolveHydraulicTileIndex(int tileX, int tileY) { return uint(tileY * 20 + tileX); }
uint resolveHydraulicInnerIndex(int tileX, int tileY) { return uint((tileY - 1) * 18 + (tileX - 1)); }

float computeHydraulicSobelSlope(int centerX, int centerY, float cellSpacingMeters) {
    const float inverseScale = 1.0 / max(8.0 * cellSpacingMeters, 1.0e-4);
    const float gradientEast = (tileElevationMeters[resolveHydraulicTileIndex(centerX + 1, centerY - 1)] +
                                2.0 * tileElevationMeters[resolveHydraulicTileIndex(centerX + 1, centerY)] +
                                tileElevationMeters[resolveHydraulicTileIndex(centerX + 1, centerY + 1)] -
                                tileElevationMeters[resolveHydraulicTileIndex(centerX - 1, centerY - 1)] -
                                2.0 * tileElevationMeters[resolveHydraulicTileIndex(centerX - 1, centerY)] -
                                tileElevationMeters[resolveHydraulicTileIndex(centerX - 1, centerY + 1)]) * inverseScale;
    const float gradientSouth = (tileElevationMeters[resolveHydraulicTileIndex(centerX - 1, centerY + 1)] +
                                 2.0 * tileElevationMeters[resolveHydraulicTileIndex(centerX, centerY + 1)] +
                                 tileElevationMeters[resolveHydraulicTileIndex(centerX + 1, centerY + 1)] -
                                 tileElevationMeters[resolveHydraulicTileIndex(centerX - 1, centerY - 1)] -
                                 2.0 * tileElevationMeters[resolveHydraulicTileIndex(centerX, centerY - 1)] -
                                 tileElevationMeters[resolveHydraulicTileIndex(centerX + 1, centerY - 1)]) * inverseScale;
    return sqrt(gradientEast * gradientEast + gradientSouth * gradientSouth);
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = hydraulicUniforms.passModeDimensionRegimeAndIteration.x;
    const uint gridDimension = hydraulicUniforms.passModeDimensionRegimeAndIteration.y;
    const uint preserveMode = hydraulicUniforms.passModeDimensionRegimeAndIteration.z;
    const float domainSpanMeters = hydraulicUniforms.cellSpacingAndOperatorWeights.w;

    if (passMode == 0u) {
        executeMesoHydraulicDownsample(sourceElevationTexture, sourceSeedMasksTexture, sourceSurfaceMaterialTexture,
                                       destinationElevationTexture, destinationFlowTexture, destinationSeedMasksTexture,
                                       destinationSurfaceMaterialTexture, dispatchThreadIdentifier.xy, gridDimension,
                                       preserveMode, hydraulicUniforms.hydraulicChannelAndLimits.y);
        return;
    }
    if (passMode == 2u) {
        executeMesoHydraulicUpsample(sourceElevationTexture, sourceFlowTexture, referenceElevationTexture,
                                     sourceSeedMasksTexture, sourceSurfaceMaterialTexture, destinationElevationTexture,
                                     destinationFlowTexture, destinationSurfaceMaterialTexture,
                                     dispatchThreadIdentifier.xy, gridDimension, preserveMode, domainSpanMeters);
        return;
    }

    const MesoHydraulicResolvedParameters parameters = resolveMesoHydraulicParameters(hydraulicUniforms, gridDimension);
    const bool thermalOnlyMode = (passMode == 3u);
    const float cellSpacingMeters = hydraulicUniforms.cellSpacingAndOperatorWeights.x;
    const float hydraulicWeight = thermalOnlyMode ? 0.0 : hydraulicUniforms.cellSpacingAndOperatorWeights.y;
    const float thermalWeight = hydraulicUniforms.cellSpacingAndOperatorWeights.z;
    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const int2 groupOriginTexel = int2(groupIdentifier.xy) * 16;

    [loop]
    for (uint loadIndex = linearLocalIndex; loadIndex < 400u; loadIndex += 256u) {
        const int2 globalTexel = groupOriginTexel + int2(int(loadIndex % 20u) - 2, int(loadIndex / 20u) - 2);
        const float elevationMeters = sampleGridTexelNearest(sourceElevationTexture, globalTexel, gridDimension).x;
        const float4 seedMaskSample = sampleGridTexelNearest(sourceSeedMasksTexture, globalTexel, gridDimension);
        const float4 materialSample =
            (preserveMode == mesoHydraulicModeGeneralRecipe)
                ? sampleGridTexelNearest(sourceSurfaceMaterialTexture, globalTexel, gridDimension)
                : float4(0.5, 0.0, 0.0, 0.0);
        tileElevationMeters[loadIndex] = elevationMeters;
        tileRockResistance[loadIndex] = resolveMesoRockResistance(
            globalTexel, gridDimension, domainSpanMeters, elevationMeters, seedMaskSample, materialSample, parameters,
            preserveMode);
        if (!thermalOnlyMode) {
            const float4 flowSample = sampleGridTexelNearest(sourceFlowTexture, globalTexel, gridDimension);
            tileWaterDepthMeters[loadIndex] = max(flowSample.x, 0.0);
            tileSedimentDepthMeters[loadIndex] = max(flowSample.y, 0.0);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    if (!thermalOnlyMode) {
        [loop]
        for (uint innerIndex = linearLocalIndex; innerIndex < 324u; innerIndex += 256u) {
            const int tileX = int(innerIndex % 18u) + 1;
            const int tileY = int(innerIndex / 18u) + 1;
            const uint sharedIndex = resolveHydraulicTileIndex(tileX, tileY);
            const float centerSurface = tileElevationMeters[sharedIndex] +
                                        tileWaterDepthMeters[sharedIndex] * parameters.freeSurfaceWaterFactor;
            const float convergenceExponent = lerp(
                1.28, parameters.channelConvergenceExponent,
                smoothstep(0.08, 0.26, computeHydraulicSobelSlope(tileX, tileY, cellSpacingMeters)));
            float weightSum = 0.0;
            float weightedDropSum = 0.0;
            [unroll]
            for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
                const int2 offset = hydraulicNeighborOffsets[directionIndex];
                const uint neighborShared = resolveHydraulicTileIndex(tileX + offset.x, tileY + offset.y);
                const float headDrop = centerSurface - (tileElevationMeters[neighborShared] +
                                                        tileWaterDepthMeters[neighborShared] * parameters.freeSurfaceWaterFactor);
                if (headDrop > 1.0e-5) {
                    const float slope = headDrop / (cellSpacingMeters * hydraulicNeighborDistanceFactors[directionIndex]);
                    const float weight = hydraulicContourWidthWeights[directionIndex] * pow(max(slope, 1.0e-6), convergenceExponent);
                    weightSum += weight;
                    weightedDropSum += weight * headDrop;
                }
            }
            const float centerWater = tileWaterDepthMeters[sharedIndex];
            const float outgoingWater =
                weightSum > 1.0e-7 ? min(centerWater * 0.92, (weightedDropSum / weightSum) * 0.46) : 0.0;
            const float outgoingFraction = centerWater > 1.0e-6 ? saturate(outgoingWater / centerWater) : 0.0;
            tileOutflowWeightSum[innerIndex] = weightSum;
            tileOutflowWaterMeters[innerIndex] = outgoingWater;
            tileOutflowSedimentMeters[innerIndex] = tileSedimentDepthMeters[sharedIndex] * outgoingFraction;
            tileConvergenceExponent[innerIndex] = convergenceExponent;
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) {
        return;
    }

    const int centerX = int(groupThreadIdentifier.x) + 2;
    const int centerY = int(groupThreadIdentifier.y) + 2;
    const uint centerShared = resolveHydraulicTileIndex(centerX, centerY);
    const uint centerInner = resolveHydraulicInnerIndex(centerX, centerY);
    const float centerHeight = tileElevationMeters[centerShared];
    const float centerResistance = tileRockResistance[centerShared];
    const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
    const bool isPlanetarySeed = (hydraulicUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const bool usePerCellWeightMaps =
        isPlanetarySeed && (hydraulicUniforms.planetaryModulationParameters.x > 0.5);
    const float2 operatorWeightsCoordinate =
        computeOperatorWeightsTextureCoordinate(dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters);
    const float4 operatorWeightsA =
        usePerCellWeightMaps ? operatorWeightsATexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsB =
        usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(0.0, 0.0, 0.0, 0.0);
    const float4 operatorWeightsC =
        usePerCellWeightMaps ? operatorWeightsCTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float effectiveHydraulicWeight =
        thermalOnlyMode ? 0.0
                        : resolveEffectivePlanetaryOperatorWeight(hydraulicWeight, operatorWeightsA.x,
                                                                  usePerCellWeightMaps);
    const float effectiveThermalWeight =
        resolveEffectivePlanetaryOperatorWeight(thermalWeight, operatorWeightsA.y, usePerCellWeightMaps);
    const float coastalTerraceAttenuation =
        usePerCellWeightMaps ? (1.0 - 0.70 * smoothstep(0.35, 0.85, operatorWeightsB.x)) : 1.0;
    const float localPiedmontTerraceWeight =
        (usePerCellWeightMaps
             ? operatorWeightsC.z
             : (isPlanetarySeed ? max(hydraulicUniforms.planetaryModulationParameters.z,
                                      hydraulicUniforms.planetaryModulationParameters.w)
                                : 0.0)) *
        coastalTerraceAttenuation;
    const bool hasPriorFlowState =
        (!thermalOnlyMode) || (hydraulicUniforms.cellSpacingAndOperatorWeights.y > 0.0);
    const float4 previousFlowState =
        hasPriorFlowState ? sampleGridTexelNearest(sourceFlowTexture, centerTexel, gridDimension)
                          : float4(0.0, 0.0, 0.0, 0.0);
    const float4 previousMaterial = (preserveMode == mesoHydraulicModeGeneralRecipe)
                                        ? sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension)
                                        : float4(0.5, 0.0, 0.0, 0.0);
    float incomingWater = 0.0, incomingSediment = 0.0, thermalHeightDelta = 0.0, neighborHeightWeightedSum = 0.0;
    float lowestNeighborHeight = centerHeight, highestNeighborHeight = centerHeight;
    const float centerWater = thermalOnlyMode ? 0.0 : tileWaterDepthMeters[centerShared];
    const float centerSurface = centerHeight + centerWater * parameters.freeSurfaceWaterFactor;

    [unroll]
    for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
        const int2 offset = hydraulicNeighborOffsets[directionIndex];
        const uint neighborShared = resolveHydraulicTileIndex(centerX + offset.x, centerY + offset.y);
        const float neighborHeight = tileElevationMeters[neighborShared];
        const float neighborDistanceMeters = cellSpacingMeters * hydraulicNeighborDistanceFactors[directionIndex];
        const float directionalFactor = (offset.x != 0 && offset.y != 0) ? 0.70710678 : 1.0;
        lowestNeighborHeight = min(lowestNeighborHeight, neighborHeight);
        highestNeighborHeight = max(highestNeighborHeight, neighborHeight);
        neighborHeightWeightedSum += neighborHeight * directionalFactor;
        if (!thermalOnlyMode) {
            const uint neighborInner = resolveHydraulicInnerIndex(centerX + offset.x, centerY + offset.y);
            const float incomingHeadDrop =
                (neighborHeight + tileWaterDepthMeters[neighborShared] * parameters.freeSurfaceWaterFactor) - centerSurface;
            const float neighborWeightSum = tileOutflowWeightSum[neighborInner];
            if (incomingHeadDrop > 1.0e-5 && neighborWeightSum > 1.0e-7) {
                const float shareToCenter =
                    (hydraulicContourWidthWeights[directionIndex] *
                     pow(max(incomingHeadDrop / neighborDistanceMeters, 1.0e-6), tileConvergenceExponent[neighborInner])) /
                    neighborWeightSum;
                incomingWater += tileOutflowWaterMeters[neighborInner] * shareToCenter;
                incomingSediment += tileOutflowSedimentMeters[neighborInner] * shareToCenter;
            }
        }
        if (effectiveThermalWeight > 1.0e-4) {
            const float heightDifference = centerHeight - neighborHeight;
            const float criticalSlope = resolveMesoThermalCriticalSlope(
                parameters, preserveMode, centerResistance, tileRockResistance[neighborShared], heightDifference);
            const float excessDropMeters = abs(heightDifference) - criticalSlope * neighborDistanceMeters;
            if (excessDropMeters > 0.0) {
                thermalHeightDelta += (heightDifference > 0.0 ? -1.0 : 1.0) * excessDropMeters *
                                      parameters.thermalRelaxationRate * effectiveThermalWeight * directionalFactor;
            }
        }
    }

    const float averageNeighborElevation = neighborHeightWeightedSum * (1.0 / 6.82842712);
    const float localSlopeMagnitude = computeHydraulicSobelSlope(centerX, centerY, cellSpacingMeters);
    if (isPlanetarySeed && preserveMode == mesoHydraulicModeGeneralRecipe && effectiveThermalWeight > 1.0e-4) {
        const float diffusiveFoothillGate =
            (1.0 - smoothstep(0.26, 0.58, localSlopeMagnitude)) * (1.0 - centerResistance * 0.62);
        thermalHeightDelta += (averageNeighborElevation - centerHeight) * parameters.thermalRelaxationRate * 0.42 *
                              effectiveThermalWeight * diffusiveFoothillGate;
    }

    const float edgeBorderFade = computeGridEdgeFade(dispatchThreadIdentifier.xy, gridDimension, 0.465, 0.495);
    float erodedMeters = 0.0, depositedMeters = 0.0, alluvialDeltaMeters = 0.0;
    float nextWater = previousFlowState.x, nextSediment = previousFlowState.y;
    if (!thermalOnlyMode) {
        const float localConcavityNormalized = (averageNeighborElevation - centerHeight) / max(cellSpacingMeters, 1.0);
        const float outgoingWater = tileOutflowWaterMeters[centerInner];
        const float arrivedSediment =
            max(tileSedimentDepthMeters[centerShared] - tileOutflowSedimentMeters[centerInner] + incomingSediment, 0.0);
        const float rainLowEdge = (preserveMode == mesoHydraulicModeGeneralRecipe && parameters.channelBaseLevelMeters > 1.0)
                                      ? (parameters.channelBaseLevelMeters - 2.0) : 54.0;
        const float orographicHeightMeters =
            isPlanetarySeed ? (centerHeight - hydraulicUniforms.worldOriginAndPlanetaryFlags.w) : centerHeight;
        nextWater = (max(centerWater - outgoingWater + incomingWater, 0.0) * (1.0 - parameters.evaporationFraction) +
                     parameters.rainfallMeters * (1.0 + 0.45 * smoothstep(280.0, 1500.0, orographicHeightMeters)) *
                         smoothstep(rainLowEdge, rainLowEdge + 76.0, centerHeight)) * edgeBorderFade;
        computeMesoErosionAndDepositionMeters(
            parameters, preserveMode, cellSpacingMeters, effectiveHydraulicWeight, 0.5 * (outgoingWater + incomingWater),
            localSlopeMagnitude, localConcavityNormalized, centerResistance, arrivedSediment, centerHeight,
            lowestNeighborHeight, highestNeighborHeight, averageNeighborElevation, localPiedmontTerraceWeight,
            isPlanetarySeed, erodedMeters, depositedMeters, alluvialDeltaMeters);
        nextSediment =
            max(arrivedSediment + erodedMeters * parameters.sedimentYieldFraction - depositedMeters, 0.0) * edgeBorderFade;
    }

    const float thermalFlowDepositMeters =
        (preserveMode == mesoHydraulicModeGeneralRecipe) ? 0.0 : max(thermalHeightDelta, 0.0);
    destinationElevationTexture.Store(
        dispatchThreadIdentifier.xy, max(centerHeight + (depositedMeters - erodedMeters + thermalHeightDelta) * edgeBorderFade, 8.0));
    destinationFlowTexture.Store(
        dispatchThreadIdentifier.xy,
        float4(nextWater, nextSediment, min(previousFlowState.z + erodedMeters, 512.0),
               min(previousFlowState.w + depositedMeters + thermalFlowDepositMeters, 512.0)));
    destinationSurfaceMaterialTexture.Store(
        dispatchThreadIdentifier.xy,
        float4(previousMaterial.x, previousMaterial.y,
               min(max(previousMaterial.z + alluvialDeltaMeters * edgeBorderFade, 0.0), 128.0),
               min(max(previousMaterial.w + max(thermalHeightDelta, 0.0) * parameters.screeDepositionGain * edgeBorderFade, 0.0), 128.0)));
}
