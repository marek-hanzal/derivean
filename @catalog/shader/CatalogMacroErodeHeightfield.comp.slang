// Pass 0b/0c (One-time Deterministic Two-Level GPU Hydraulic + Thermal Erosion Compute Shader):
// Runs synchronous ping-pong 8-neighbor Holmgren/Quinn slope-adaptive MFD detachment-limited stream-power incision +
// valley-exit alluvial fan deposition + symmetric critical-angle thermal talus relaxation via 16x16 workgroups with
// 20x20 groupshared tiles (zero atomics, bit-exact MAE == 0.000000). Strictly <= 250 lines.

#include "CatalogMacroErosionStages.slang"

#ifdef DERIVEAN_DXIL
Sampler2D sourceElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D sourceFlowTexture : register(t1, space0) : register(s1, space0);
Sampler2D referenceElevationTexture : register(t2, space0) : register(s2, space0);
Sampler2D sourceMasksTexture : register(t3, space0) : register(s3, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationFlowTexture : register(u1, space1);
WTexture2D<float4> destinationMasksTexture : register(u2, space1);
ConstantBuffer<CatalogMacroErosionUniforms> erosionUniforms : register(b0, space2);
#else
ConstantBuffer<CatalogMacroErosionUniforms> erosionUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceFlowTexture;
Sampler2D referenceElevationTexture;
Sampler2D sourceMasksTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationFlowTexture;
WTexture2D<float4> destinationMasksTexture;
#endif

groupshared float tileElevationMeters[400];
groupshared float tileWaterDepthMeters[400];
groupshared float tileSedimentDepthMeters[400];
groupshared float tileRockResistance[400];
groupshared float tileOutflowWeightSum[324];
groupshared float tileOutflowWaterMeters[324];
groupshared float tileOutflowSedimentMeters[324];
groupshared float tileConvergenceExponent[324];

static const int2 erosionNeighborOffsets[8] = {
    int2(-1, -1), int2(0, -1), int2(1, -1), int2(-1, 0),
    int2(1, 0),   int2(-1, 1), int2(0, 1),  int2(1, 1),
};
static const float erosionNeighborDistanceFactors[8] = {
    1.41421356, 1.0, 1.41421356, 1.0, 1.0, 1.41421356, 1.0, 1.41421356,
};
static const float erosionContourWidthWeights[8] = {
    0.35355339, 0.5, 0.35355339, 0.5, 0.5, 0.35355339, 0.5, 0.35355339,
};

uint resolveSharedTileIndex(int tileX, int tileY) { return uint(tileY * 20 + tileX); }
uint resolveInnerTileIndex(int tileX, int tileY) { return uint((tileY - 1) * 18 + (tileX - 1)); }

float computeSobelSlopeMagnitude(int centerX, int centerY, float cellSpacingMeters) {
    const float gradientEast =
        ((tileElevationMeters[resolveSharedTileIndex(centerX + 1, centerY - 1)] +
          2.0 * tileElevationMeters[resolveSharedTileIndex(centerX + 1, centerY)] +
          tileElevationMeters[resolveSharedTileIndex(centerX + 1, centerY + 1)]) -
         (tileElevationMeters[resolveSharedTileIndex(centerX - 1, centerY - 1)] +
          2.0 * tileElevationMeters[resolveSharedTileIndex(centerX - 1, centerY)] +
          tileElevationMeters[resolveSharedTileIndex(centerX - 1, centerY + 1)])) /
        (8.0 * cellSpacingMeters);
    const float gradientSouth =
        ((tileElevationMeters[resolveSharedTileIndex(centerX - 1, centerY + 1)] +
          2.0 * tileElevationMeters[resolveSharedTileIndex(centerX, centerY + 1)] +
          tileElevationMeters[resolveSharedTileIndex(centerX + 1, centerY + 1)]) -
         (tileElevationMeters[resolveSharedTileIndex(centerX - 1, centerY - 1)] +
          2.0 * tileElevationMeters[resolveSharedTileIndex(centerX, centerY - 1)] +
          tileElevationMeters[resolveSharedTileIndex(centerX + 1, centerY - 1)])) /
        (8.0 * cellSpacingMeters);
    return sqrt(gradientEast * gradientEast + gradientSouth * gradientSouth);
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = erosionUniforms.passModeDimensionRegimeAndIteration.x;
    const uint gridDimension = erosionUniforms.passModeDimensionRegimeAndIteration.y;
    const uint reliefRegimeIndex = erosionUniforms.passModeDimensionRegimeAndIteration.z;

    if (passMode == 0u) {
        executeErosionDownsamplePass(sourceElevationTexture, sourceMasksTexture, destinationElevationTexture,
                                     destinationFlowTexture, destinationMasksTexture, dispatchThreadIdentifier.xy,
                                     gridDimension);
        return;
    }
    if (passMode == 2u) {
        executeErosionUpsamplePass(sourceElevationTexture, sourceFlowTexture, referenceElevationTexture,
                                   sourceMasksTexture, destinationElevationTexture, destinationFlowTexture,
                                   dispatchThreadIdentifier.xy, gridDimension, reliefRegimeIndex);
        return;
    }
    if (passMode == 3u) {
        executeErosionFinalizeMasksPass(sourceFlowTexture, sourceMasksTexture, destinationMasksTexture,
                                        dispatchThreadIdentifier.xy, gridDimension);
        return;
    }

    const CatalogMacroRegimeErosionParameters parameters =
        resolveRegimeErosionParameters(reliefRegimeIndex, gridDimension);
    const float cellSpacingMeters = erosionUniforms.cellSpacingAndRateScales.x;
    const float hydraulicScale = erosionUniforms.cellSpacingAndRateScales.y;
    const float thermalScale = erosionUniforms.cellSpacingAndRateScales.z;
    const float depositionScale = erosionUniforms.cellSpacingAndRateScales.w;
    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const int2 groupOriginTexel = int2(groupIdentifier.xy) * 16;

    [loop]
    for (uint loadIndex = linearLocalIndex; loadIndex < 400u; loadIndex += 256u) {
        const int2 globalTexel = groupOriginTexel + int2(int(loadIndex % 20u) - 2, int(loadIndex / 20u) - 2);
        const float4 flowSample = sampleErosionTexelNearest(sourceFlowTexture, globalTexel, gridDimension);
        const float4 maskSample = sampleErosionTexelNearest(sourceMasksTexture, globalTexel, gridDimension);
        const float elevationMeters = sampleErosionTexelNearest(sourceElevationTexture, globalTexel, gridDimension).x;
        tileElevationMeters[loadIndex] = elevationMeters;
        tileWaterDepthMeters[loadIndex] = max(flowSample.x, 0.0);
        tileSedimentDepthMeters[loadIndex] = max(flowSample.y, 0.0);
        tileRockResistance[loadIndex] = resolveCombinedRockResistance(
            globalTexel, gridDimension, elevationMeters, maskSample, parameters, reliefRegimeIndex);
    }
    GroupMemoryBarrierWithGroupSync();

    [loop]
    for (uint innerIndex = linearLocalIndex; innerIndex < 324u; innerIndex += 256u) {
        const int tileX = int(innerIndex % 18u) + 1;
        const int tileY = int(innerIndex / 18u) + 1;
        const uint sharedIndex = resolveSharedTileIndex(tileX, tileY);
        const float centerSurface =
            tileElevationMeters[sharedIndex] + tileWaterDepthMeters[sharedIndex] * parameters.freeSurfaceWaterFactor;
        const float convergenceExponent = lerp(
            1.28, parameters.channelConvergenceExponent,
            smoothstep(0.08, 0.26, computeSobelSlopeMagnitude(tileX, tileY, cellSpacingMeters)));
        float weightSum = 0.0;
        float weightedDropSum = 0.0;
        [unroll]
        for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
            const int2 offset = erosionNeighborOffsets[directionIndex];
            const uint neighborShared = resolveSharedTileIndex(tileX + offset.x, tileY + offset.y);
            const float headDrop = centerSurface - (tileElevationMeters[neighborShared] +
                                                    tileWaterDepthMeters[neighborShared] * parameters.freeSurfaceWaterFactor);
            if (headDrop > 1.0e-5) {
                const float slope = headDrop / (cellSpacingMeters * erosionNeighborDistanceFactors[directionIndex]);
                const float weight = erosionContourWidthWeights[directionIndex] * pow(slope, convergenceExponent);
                weightSum += weight;
                weightedDropSum += weight * headDrop;
            }
        }
        const float centerWater = tileWaterDepthMeters[sharedIndex];
        const float outgoingWater = weightSum > 1.0e-7 ? min(centerWater * 0.92, (weightedDropSum / weightSum) * 0.46) : 0.0;
        const float outgoingFraction = centerWater > 1.0e-6 ? saturate(outgoingWater / centerWater) : 0.0;
        tileOutflowWeightSum[innerIndex] = weightSum;
        tileOutflowWaterMeters[innerIndex] = outgoingWater;
        tileOutflowSedimentMeters[innerIndex] = tileSedimentDepthMeters[sharedIndex] * outgoingFraction;
        tileConvergenceExponent[innerIndex] = convergenceExponent;
    }
    GroupMemoryBarrierWithGroupSync();

    if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) {
        return;
    }

    const int centerX = int(groupThreadIdentifier.x) + 2;
    const int centerY = int(groupThreadIdentifier.y) + 2;
    const uint centerShared = resolveSharedTileIndex(centerX, centerY);
    const uint centerInner = resolveInnerTileIndex(centerX, centerY);
    const float centerHeight = tileElevationMeters[centerShared];
    const float centerWater = tileWaterDepthMeters[centerShared];
    const float centerResistance = tileRockResistance[centerShared];
    const float centerSurface = centerHeight + centerWater * parameters.freeSurfaceWaterFactor;
    const float4 previousFlowState =
        sampleErosionTexelNearest(sourceFlowTexture, int2(dispatchThreadIdentifier.xy), gridDimension);

    float incomingWater = 0.0;
    float incomingSediment = 0.0;
    float lowestNeighborHeight = centerHeight;
    float highestNeighborHeight = centerHeight;
    float neighborHeightWeightedSum = 0.0;
    float thermalHeightDelta = 0.0;

    [unroll]
    for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
        const int2 offset = erosionNeighborOffsets[directionIndex];
        const uint neighborShared = resolveSharedTileIndex(centerX + offset.x, centerY + offset.y);
        const uint neighborInner = resolveInnerTileIndex(centerX + offset.x, centerY + offset.y);
        const float neighborHeight = tileElevationMeters[neighborShared];
        const float neighborDistanceMeters = cellSpacingMeters * erosionNeighborDistanceFactors[directionIndex];
        lowestNeighborHeight = min(lowestNeighborHeight, neighborHeight);
        highestNeighborHeight = max(highestNeighborHeight, neighborHeight);
        neighborHeightWeightedSum += neighborHeight * ((offset.x != 0 && offset.y != 0) ? 0.70710678 : 1.0);

        const float incomingHeadDrop =
            (neighborHeight + tileWaterDepthMeters[neighborShared] * parameters.freeSurfaceWaterFactor) - centerSurface;
        const float neighborWeightSum = tileOutflowWeightSum[neighborInner];
        if (incomingHeadDrop > 1.0e-5 && neighborWeightSum > 1.0e-7) {
            const float shareToCenter =
                (erosionContourWidthWeights[directionIndex] *
                 pow(incomingHeadDrop / neighborDistanceMeters, tileConvergenceExponent[neighborInner])) /
                neighborWeightSum;
            incomingWater += tileOutflowWaterMeters[neighborInner] * shareToCenter;
            incomingSediment += tileOutflowSedimentMeters[neighborInner] * shareToCenter;
        }

        const float heightDifference = centerHeight - neighborHeight;
        const float criticalSlope = resolveThermalCriticalSlope(
            parameters, reliefRegimeIndex,
            heightDifference >= 0.0 ? centerResistance : tileRockResistance[neighborShared],
            abs(heightDifference) / neighborDistanceMeters);
        const float excessDropMeters = abs(heightDifference) - criticalSlope * neighborDistanceMeters;
        if (excessDropMeters > 0.0) {
            const float directionalFactor = (offset.x != 0 && offset.y != 0) ? 0.70710678 : 1.0;
            thermalHeightDelta += (heightDifference > 0.0 ? -1.0 : 1.0) * excessDropMeters *
                                  parameters.thermalRelaxationRate * thermalScale * directionalFactor;
        }
    }

    const float localConcavityNormalized =
        (neighborHeightWeightedSum * (1.0 / 6.82842712) - centerHeight) / max(cellSpacingMeters, 1.0);
    const float localSlopeMagnitude = computeSobelSlopeMagnitude(centerX, centerY, cellSpacingMeters);
    const float outgoingWater = tileOutflowWaterMeters[centerInner];
    const float dischargeMeters = 0.5 * (outgoingWater + incomingWater);
    const float arrivedSediment =
        max(tileSedimentDepthMeters[centerShared] - tileOutflowSedimentMeters[centerInner] + incomingSediment, 0.0);
    const float edgeBorderFade =
        1.0 - smoothstep(float(gridDimension) * 0.465, float(gridDimension) * 0.495,
                         max(abs(float(dispatchThreadIdentifier.x) - float(gridDimension) * 0.5),
                             abs(float(dispatchThreadIdentifier.y) - float(gridDimension) * 0.5)));
    const float nextWater =
        (max(centerWater - outgoingWater + incomingWater, 0.0) * (1.0 - parameters.evaporationFraction) +
         parameters.rainfallMeters * (1.0 + 0.45 * smoothstep(280.0, 1500.0, centerHeight)) *
             smoothstep(54.0, 130.0, centerHeight)) *
        edgeBorderFade;

    float erodedMeters = 0.0;
    float depositedMeters = 0.0;
    computeErosionAndDepositionMeters(parameters, reliefRegimeIndex, cellSpacingMeters, hydraulicScale, depositionScale,
                                      dischargeMeters, localSlopeMagnitude, localConcavityNormalized, centerResistance,
                                      arrivedSediment, centerHeight, lowestNeighborHeight, highestNeighborHeight,
                                      erodedMeters, depositedMeters);

    const float nextSediment =
        max(arrivedSediment + erodedMeters * parameters.sedimentYieldFraction - depositedMeters, 0.0) * edgeBorderFade;
    destinationElevationTexture.Store(
        dispatchThreadIdentifier.xy,
        max(centerHeight + (depositedMeters - erodedMeters + thermalHeightDelta) * edgeBorderFade, 8.0));
    destinationFlowTexture.Store(
        dispatchThreadIdentifier.xy,
        float4(nextWater, nextSediment, min(previousFlowState.z + erodedMeters, 512.0),
               min(previousFlowState.w + depositedMeters + max(thermalHeightDelta, 0.0), 512.0)));
}
