// Cohesive unified compute pass for Operators 8..11 of MesoSurfaceEvolutionPipeline (Modes 0..8, 263 lines):
// deterministic 16x16 workgroups with 20x20 groupshared tiles (zero atomics, bit-exact determinism, zero abbreviations).

#include "meso-evolution/MesoExtendedCellularCommit.slang"

#ifdef DERIVEAN_DXIL
Sampler2D sourceElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D sourceSurfaceMaterialTexture : register(t1, space0) : register(s1, space0);
Sampler2D sourceExtendedStateTexture : register(t2, space0) : register(s2, space0);
Sampler2D sourceTransientFlowTexture : register(t3, space0) : register(s3, space0);
Sampler2D referenceCoarseElevationTexture : register(t4, space0) : register(s4, space0);
Sampler2D referenceFineElevationTexture : register(t5, space0) : register(s5, space0);
Sampler2D referenceFineMaterialTexture : register(t6, space0) : register(s6, space0);
Sampler2D referenceFineExtendedStateTexture : register(t7, space0) : register(s7, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationSurfaceMaterialTexture : register(u1, space1);
WTexture2D<float4> destinationExtendedStateTexture : register(u2, space1);
WTexture2D<float4> destinationTransientFlowTexture : register(u3, space1);
ConstantBuffer<MesoExtendedOperatorUniforms> extendedUniforms : register(b0, space2);
#else
ConstantBuffer<MesoExtendedOperatorUniforms> extendedUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceSurfaceMaterialTexture;
Sampler2D sourceExtendedStateTexture;
Sampler2D sourceTransientFlowTexture;
Sampler2D referenceCoarseElevationTexture;
Sampler2D referenceFineElevationTexture;
Sampler2D referenceFineMaterialTexture;
Sampler2D referenceFineExtendedStateTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationSurfaceMaterialTexture;
WTexture2D<float4> destinationExtendedStateTexture;
WTexture2D<float4> destinationTransientFlowTexture;
#endif

groupshared float tileExtendedElevation[400];
groupshared float tileExtendedFlowDepth[400];
groupshared float tileExtendedFlowTemperature[400];
groupshared float tileExtendedOutflowWeightSum[324];
groupshared float tileExtendedOutflowDepth[324];
groupshared float4 tileSectorCandidates[192];
groupshared float4 tileSectorWinners[3];

void executeLandslideNucleationPass(uint3 dispatchThreadIdentifier, uint3 groupThreadIdentifier, uint gridDimension) {
    const bool isPlanetarySeed = (extendedUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    if (isPlanetarySeed) {
        if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) { return; }
        const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
        evaluatePlanetaryWorldLockedLandslideExcavation(
            sourceElevationTexture, sourceSurfaceMaterialTexture, dispatchThreadIdentifier.xy, gridDimension,
            sampleGridTexelNearest(sourceElevationTexture, centerTexel, gridDimension).x,
            sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension),
            sampleGridTexelNearest(sourceExtendedStateTexture, centerTexel, gridDimension), extendedUniforms,
            destinationElevationTexture, destinationSurfaceMaterialTexture, destinationExtendedStateTexture,
            destinationTransientFlowTexture);
        return;
    }

    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const uint triggerSeed =
        extendedUniforms.passModeDimensionIterationAndSeed.w ^ extendedUniforms.landslideSeedAndCounts.x;
    if (linearLocalIndex < 192u) {
        const int2 candidateTexel = resolveLandslideSectorCandidateTexel(linearLocalIndex);
        const float4 evaluated = evaluateLandslideCandidateScore(
            sourceElevationTexture, sourceSurfaceMaterialTexture, candidateTexel, gridDimension,
            extendedUniforms.cellSpacingDomainWeightAndFlags.x, extendedUniforms.landslideThresholdsAndRunout.x, 180.0,
            candidateTexel, triggerSeed);
        tileSectorCandidates[linearLocalIndex] =
            float4(evaluated.x, float(candidateTexel.x), float(candidateTexel.y), atan2(evaluated.z, evaluated.y));
    }
    GroupMemoryBarrierWithGroupSync();
    if (linearLocalIndex < 3u) {
        float4 bestCandidate = float4(0.0, 256.0, 256.0, 0.0);
        const uint sectorStartOffset = linearLocalIndex * 64u;
        for (uint candidateOffset = 0u; candidateOffset < 64u; ++candidateOffset) {
            const float4 candidate = tileSectorCandidates[sectorStartOffset + candidateOffset];
            if (candidate.x > bestCandidate.x) { bestCandidate = candidate; }
        }
        tileSectorWinners[linearLocalIndex] = bestCandidate;
    }
    GroupMemoryBarrierWithGroupSync();
    if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) { return; }
    const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
    evaluateLandslideSectorExcavation(
        dispatchThreadIdentifier.xy, gridDimension,
        sampleGridTexelNearest(sourceElevationTexture, centerTexel, gridDimension).x,
        sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension),
        sampleGridTexelNearest(sourceExtendedStateTexture, centerTexel, gridDimension), tileSectorWinners[0],
        tileSectorWinners[1], tileSectorWinners[2], extendedUniforms, destinationElevationTexture,
        destinationSurfaceMaterialTexture, destinationExtendedStateTexture, destinationTransientFlowTexture);
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = extendedUniforms.passModeDimensionIterationAndSeed.x;
    const uint gridDimension = extendedUniforms.passModeDimensionIterationAndSeed.y;
    const uint packedFlags = uint(round(extendedUniforms.cellSpacingDomainWeightAndFlags.w));
    const bool isFineLevel = ((packedFlags & 1u) != 0u);
    const bool hasPriorExtendedState = ((packedFlags & 2u) != 0u);
    const bool isFinalCoarseStep = ((packedFlags & 4u) != 0u);

    if (passMode == 0u) {
        executeMesoExtendedDownsample(sourceElevationTexture, sourceSurfaceMaterialTexture, sourceExtendedStateTexture,
                                      destinationElevationTexture, destinationSurfaceMaterialTexture,
                                      destinationExtendedStateTexture, destinationTransientFlowTexture,
                                      dispatchThreadIdentifier.xy, gridDimension, hasPriorExtendedState);
        return;
    }
    if (passMode == 2u || passMode == 6u || passMode == 8u) {
        executeMesoExtendedUpsample(sourceElevationTexture, sourceSurfaceMaterialTexture, sourceExtendedStateTexture,
                                    sourceTransientFlowTexture, referenceCoarseElevationTexture,
                                    referenceFineElevationTexture, referenceFineMaterialTexture,
                                    referenceFineExtendedStateTexture, destinationElevationTexture,
                                    destinationSurfaceMaterialTexture, destinationExtendedStateTexture, passMode,
                                    dispatchThreadIdentifier.xy, gridDimension, hasPriorExtendedState, extendedUniforms);
        return;
    }
    if (passMode == 4u) {
        executeLandslideNucleationPass(dispatchThreadIdentifier, groupThreadIdentifier, gridDimension);
        return;
    }

    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const int2 groupOriginTexel = int2(groupIdentifier.xy) * 16;
    const float cellSpacingMeters = extendedUniforms.cellSpacingDomainWeightAndFlags.x;
    const float domainSpanMeters = extendedUniforms.cellSpacingDomainWeightAndFlags.y;
    const bool isCellularFlowMode = (passMode == 1u || passMode == 5u);

    [loop]
    for (uint loadIndex = linearLocalIndex; loadIndex < 400u; loadIndex += 256u) {
        const int2 globalTexel = groupOriginTexel + int2(int(loadIndex % 20u) - 2, int(loadIndex / 20u) - 2);
        tileExtendedElevation[loadIndex] = sampleGridTexelNearest(sourceElevationTexture, globalTexel, gridDimension).x;
        if (isCellularFlowMode) {
            const float4 flowSample = sampleGridTexelNearest(sourceTransientFlowTexture, globalTexel, gridDimension);
            tileExtendedFlowDepth[loadIndex] = (passMode == 1u) ? max(flowSample.x, 0.0) : max(flowSample.y, 0.0);
            tileExtendedFlowTemperature[loadIndex] = (passMode == 1u) ? saturate(flowSample.y) : 1.0;
        }
    }
    GroupMemoryBarrierWithGroupSync();

    const float activeYieldMeters = (passMode == 1u) ? extendedUniforms.effusiveRheologyAndCooling.y
                                                     : lerp(1.4, 0.28, extendedUniforms.landslideThresholdsAndRunout.z);
    if (isCellularFlowMode) {
        [loop]
        for (uint innerIndex = linearLocalIndex; innerIndex < 324u; innerIndex += 256u) {
            const int tileX = int(innerIndex % 18u) + 1;
            const int tileY = int(innerIndex / 18u) + 1;
            const uint sharedIndex = resolveExtendedTileIndex(tileX, tileY);
            const float centerDepth = tileExtendedFlowDepth[sharedIndex];
            const float centerTemperature = tileExtendedFlowTemperature[sharedIndex];
            const float centerSurface = tileExtendedElevation[sharedIndex] + centerDepth;
            float weightSum = 0.0;
            float weightedExcess = 0.0;
            if (centerDepth > 0.04) {
                [unroll]
                for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
                    const int2 offset = extendedNeighborOffsets[directionIndex];
                    const uint neighborShared = resolveExtendedTileIndex(tileX + offset.x, tileY + offset.y);
                    float excessDrop = 0.0;
                    const float weight = evaluateCellularFlowWeight(
                        directionIndex,
                        centerSurface - (tileExtendedElevation[neighborShared] + tileExtendedFlowDepth[neighborShared]),
                        centerTemperature, activeYieldMeters, cellSpacingMeters, excessDrop);
                    weightSum += weight;
                    weightedExcess += weight * max(excessDrop, 0.0);
                }
            }
            const float flowMobility = (passMode == 1u)
                                           ? lerp(0.22, 0.96, centerTemperature)
                                           : lerp(0.42, 0.94, extendedUniforms.landslideThresholdsAndRunout.z);
            tileExtendedOutflowWeightSum[innerIndex] = weightSum;
            tileExtendedOutflowDepth[innerIndex] =
                (weightSum > 1.0e-7) ? min(centerDepth * 0.92 * flowMobility, (weightedExcess / weightSum) * 0.49) : 0.0;
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) { return; }
    const int centerX = int(groupThreadIdentifier.x) + 2;
    const int centerY = int(groupThreadIdentifier.y) + 2;
    const uint centerShared = resolveExtendedTileIndex(centerX, centerY);
    const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
    const float centerElevation = tileExtendedElevation[centerShared];
    const float4 centerMaterial = sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension);
    const float4 centerExtended = sampleGridTexelNearest(sourceExtendedStateTexture, centerTexel, gridDimension);
    const float4 centerTransient = sampleGridTexelNearest(sourceTransientFlowTexture, centerTexel, gridDimension);
    const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
        dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters, extendedUniforms.worldOriginAndPlanetaryFlags.xy);
    const float edgeBorderFade = computeGridEdgeFade(dispatchThreadIdentifier.xy, gridDimension, 0.465, 0.496);
    const float eastElevation = tileExtendedElevation[resolveExtendedTileIndex(centerX + 1, centerY)];
    const float westElevation = tileExtendedElevation[resolveExtendedTileIndex(centerX - 1, centerY)];
    const float southElevation = tileExtendedElevation[resolveExtendedTileIndex(centerX, centerY + 1)];
    const float northElevation = tileExtendedElevation[resolveExtendedTileIndex(centerX, centerY - 1)];
    const float2 gradientEastSouth =
        float2(eastElevation - westElevation, southElevation - northElevation) / max(2.0 * cellSpacingMeters, 1.0);
    const float localSlopeMagnitude = length(gradientEastSouth);

    if (isCellularFlowMode) {
        const uint centerInner = resolveExtendedInnerIndex(centerX, centerY);
        const float centerDepth = tileExtendedFlowDepth[centerShared];
        const float centerSurface = centerElevation + centerDepth;
        float incomingDepth = 0.0, incomingHeat = 0.0;
        float2 incomingMomentum = float2(0.0, 0.0);
        [unroll]
        for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
            const int2 offset = extendedNeighborOffsets[directionIndex];
            const uint neighborShared = resolveExtendedTileIndex(centerX + offset.x, centerY + offset.y);
            const uint neighborInner = resolveExtendedInnerIndex(centerX + offset.x, centerY + offset.y);
            const float neighborWeightSum = tileExtendedOutflowWeightSum[neighborInner];
            if (neighborWeightSum <= 1.0e-7) { continue; }
            float excessDrop = 0.0;
            const float weight = evaluateCellularFlowWeight(
                directionIndex,
                (tileExtendedElevation[neighborShared] + tileExtendedFlowDepth[neighborShared]) - centerSurface,
                tileExtendedFlowTemperature[neighborShared], activeYieldMeters, cellSpacingMeters, excessDrop);
            if (weight > 0.0) {
                const float inflowDepth = tileExtendedOutflowDepth[neighborInner] * (weight / neighborWeightSum);
                incomingDepth += inflowDepth;
                incomingHeat += inflowDepth * tileExtendedFlowTemperature[neighborShared];
                incomingMomentum += float2(-float(offset.x), -float(offset.y)) *
                                    (inflowDepth / extendedNeighborDistances[directionIndex]);
            }
        }
        const float remainingDepth = max(centerDepth - tileExtendedOutflowDepth[centerInner], 0.0);
        const float baselineCoarseElevation =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel, gridDimension).x;
        if (passMode == 1u) {
            commitCellularEffusiveStep(destinationElevationTexture, destinationSurfaceMaterialTexture,
                                       destinationExtendedStateTexture, destinationTransientFlowTexture,
                                       dispatchThreadIdentifier.xy, domainHorizontalMeters, baselineCoarseElevation,
                                       centerMaterial, centerExtended, centerTransient, remainingDepth, incomingDepth,
                                       incomingHeat, tileExtendedFlowTemperature[centerShared], edgeBorderFade,
                                       isFinalCoarseStep, extendedUniforms);
            return;
        }
        commitCellularMassWastingStep(destinationElevationTexture, destinationSurfaceMaterialTexture,
                                      destinationExtendedStateTexture, destinationTransientFlowTexture,
                                      dispatchThreadIdentifier.xy, centerElevation, baselineCoarseElevation,
                                      centerMaterial, centerExtended, centerTransient, remainingDepth, incomingDepth,
                                      incomingMomentum, localSlopeMagnitude, edgeBorderFade, isFinalCoarseStep);
        return;
    }
    if (passMode == 3u) {
        executeKarstModeAndCommit(dispatchThreadIdentifier.xy, domainHorizontalMeters, centerElevation, centerMaterial,
                                  centerExtended, centerTransient, gradientEastSouth, localSlopeMagnitude,
                                  0.25 * (eastElevation + westElevation + southElevation + northElevation),
                                  edgeBorderFade, isFineLevel, extendedUniforms, destinationElevationTexture,
                                  destinationSurfaceMaterialTexture, destinationExtendedStateTexture,
                                  destinationTransientFlowTexture);
        return;
    }
    executeFreezeThawAndExfoliationMode(referenceCoarseElevationTexture, referenceFineElevationTexture,
                                        sourceTransientFlowTexture, destinationElevationTexture,
                                        destinationSurfaceMaterialTexture, destinationExtendedStateTexture,
                                        destinationTransientFlowTexture, dispatchThreadIdentifier.xy, centerTexel,
                                        gridDimension, cellSpacingMeters, domainHorizontalMeters, centerElevation,
                                        centerMaterial, centerExtended, centerTransient, localSlopeMagnitude,
                                        edgeBorderFade, isFineLevel, extendedUniforms);
}
