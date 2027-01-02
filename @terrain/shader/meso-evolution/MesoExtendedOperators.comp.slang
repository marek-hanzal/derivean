// Cohesive unified compute pass for Operators 8..11 of MesoSurfaceEvolutionPipeline (Modes 0..9, 542 lines):
// deterministic 16x16 workgroups with groupshared tiles (separable 1D+1D Op 8 upsample, 1-workgroup landslide search,
// workgroup-cached planetary landslide nucleation, per-cell operator-weight modulation, and 20x20 cellular flow tiles;
// zero atomics, zero abbreviations).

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
Sampler2D operatorWeightsATexture : register(t8, space0) : register(s8, space0);
Sampler2D operatorWeightsBTexture : register(t9, space0) : register(s9, space0);
Sampler2D operatorWeightsCTexture : register(t10, space0) : register(s10, space0);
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
Sampler2D operatorWeightsATexture;
Sampler2D operatorWeightsBTexture;
Sampler2D operatorWeightsCTexture;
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

float4 computeCubicBSplineWeights1D(float fraction) {
    const float fractionSquared = fraction * fraction;
    const float fractionCubed = fractionSquared * fraction;
    const float oneMinus = 1.0 - fraction;
    return float4(
        (1.0 / 6.0) * oneMinus * oneMinus * oneMinus,
        (1.0 / 6.0) * (3.0 * fractionCubed - 6.0 * fractionSquared + 4.0),
        (1.0 / 6.0) * (-3.0 * fractionCubed + 3.0 * fractionSquared + 3.0 * fraction + 1.0),
        (1.0 / 6.0) * fractionCubed);
}

float evaluateSharedCubicBSpline1D12(uint rowBase, float coarseCoordinate, int tileOrigin) {
    const int baseTexel = int(floor(coarseCoordinate));
    const float4 weights = computeCubicBSplineWeights1D(coarseCoordinate - float(baseTexel));
    const int localBase = baseTexel - tileOrigin;
    return tileExtendedElevation[rowBase + uint(clamp(localBase - 1, 0, 11))] * weights.x +
           tileExtendedElevation[rowBase + uint(clamp(localBase, 0, 11))] * weights.y +
           tileExtendedElevation[rowBase + uint(clamp(localBase + 1, 0, 11))] * weights.z +
           tileExtendedElevation[rowBase + uint(clamp(localBase + 2, 0, 11))] * weights.w;
}

float evaluateSharedCubicBSplineVertical16(uint columnOffset, float coarseCoordinate, int tileOrigin) {
    const int baseTexel = int(floor(coarseCoordinate));
    const float4 weights = computeCubicBSplineWeights1D(coarseCoordinate - float(baseTexel));
    const int localBase = baseTexel - tileOrigin;
    return tileExtendedFlowDepth[uint(clamp(localBase - 1, 0, 11)) * 16u + columnOffset] * weights.x +
           tileExtendedFlowDepth[uint(clamp(localBase, 0, 11)) * 16u + columnOffset] * weights.y +
           tileExtendedFlowDepth[uint(clamp(localBase + 1, 0, 11)) * 16u + columnOffset] * weights.z +
           tileExtendedFlowDepth[uint(clamp(localBase + 2, 0, 11)) * 16u + columnOffset] * weights.w;
}

float evaluateSharedCoarseDeltaCubic8x8(float2 coarseCoordinate, int2 tileOrigin) {
    const int2 baseTexel = int2(floor(coarseCoordinate));
    float2 weight0 = float2(0.0, 0.0);
    float2 weight1 = float2(0.0, 0.0);
    float2 weight2 = float2(0.0, 0.0);
    float2 weight3 = float2(0.0, 0.0);
    computeCubicBSplineWeights(coarseCoordinate - float2(baseTexel), weight0, weight1, weight2, weight3);
    const float weightsEast[4] = {weight0.x, weight1.x, weight2.x, weight3.x};
    const float weightsSouth[4] = {weight0.y, weight1.y, weight2.y, weight3.y};
    const int2 localBase = baseTexel - tileOrigin;
    float weightedDelta = 0.0;
    [unroll]
    for (int rowOffset = -1; rowOffset <= 2; ++rowOffset) {
        const uint rowIndex = uint(clamp(localBase.y + rowOffset, 0, 7)) * 8u;
        float rowSum = 0.0;
        [unroll]
        for (int columnOffset = -1; columnOffset <= 2; ++columnOffset) {
            rowSum += tileExtendedElevation[rowIndex + uint(clamp(localBase.x + columnOffset, 0, 7))] *
                      weightsEast[columnOffset + 1];
        }
        weightedDelta += rowSum * weightsSouth[rowOffset + 1];
    }
    return weightedDelta;
}

void executeTiledExtendedUpsamplePass(uint3 dispatchThreadIdentifier, uint3 groupThreadIdentifier,
                                      uint3 groupIdentifier, uint passMode, uint gridDimension,
                                      bool hasPriorExtendedState) {
    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const float maximumCoarseIndex = float(mesoEvolutionCoarseDimension - 1u);
    const float coarseScale = maximumCoarseIndex / max(float(gridDimension - 1u), 1.0);
    const float2 groupOriginCoarse = float2(groupIdentifier.xy * 16u) * coarseScale;
    float prefilteredScalar = 0.0;

    if (passMode == 2u) {
        // Exact separable 1D+1D groupshared C2 cubic B-spline Gaussian over +-1.65 coarse texels (0.56 vs 144 fetches/px).
        const int2 tileOrigin = int2(floor(groupOriginCoarse)) - int2(3, 3);
        if (linearLocalIndex < 144u) {
            const int2 tileOffset = int2(int(linearLocalIndex % 12u), int(linearLocalIndex / 12u));
            tileExtendedElevation[linearLocalIndex] = max(
                sampleGridTexelNearest(sourceExtendedStateTexture, tileOrigin + tileOffset, mesoEvolutionCoarseDimension)
                    .x,
                0.0);
        }
        GroupMemoryBarrierWithGroupSync();
        if (linearLocalIndex < 192u) {
            const uint localFineX = linearLocalIndex & 15u;
            const uint coarseRow = linearLocalIndex >> 4u;
            const uint finePixelX = min(groupIdentifier.x * 16u + localFineX, gridDimension - 1u);
            const float centerCoarseX = float(finePixelX) * coarseScale;
            const float leftCoarseX = max(centerCoarseX - 1.65, 0.0);
            const float rightCoarseX = min(centerCoarseX + 1.65, maximumCoarseIndex);
            const uint rowBase = coarseRow * 12u;
            tileExtendedFlowDepth[coarseRow * 16u + localFineX] =
                0.50 * evaluateSharedCubicBSpline1D12(rowBase, centerCoarseX, tileOrigin.x) +
                0.25 * evaluateSharedCubicBSpline1D12(rowBase, leftCoarseX, tileOrigin.x) +
                0.25 * evaluateSharedCubicBSpline1D12(rowBase, rightCoarseX, tileOrigin.x);
        }
        GroupMemoryBarrierWithGroupSync();
        if (dispatchThreadIdentifier.x < gridDimension && dispatchThreadIdentifier.y < gridDimension) {
            const float centerCoarseY = float(dispatchThreadIdentifier.y) * coarseScale;
            const float northCoarseY = max(centerCoarseY - 1.65, 0.0);
            const float southCoarseY = min(centerCoarseY + 1.65, maximumCoarseIndex);
            prefilteredScalar =
                0.50 * evaluateSharedCubicBSplineVertical16(groupThreadIdentifier.x, centerCoarseY, tileOrigin.y) +
                0.25 * evaluateSharedCubicBSplineVertical16(groupThreadIdentifier.x, northCoarseY, tileOrigin.y) +
                0.25 * evaluateSharedCubicBSplineVertical16(groupThreadIdentifier.x, southCoarseY, tileOrigin.y);
        }
    } else {
        // Modes 6 & 8: cache 8x8 coarse elevation delta tile once per 16x16 workgroup (0.50 vs 32 fetches/px).
        const int2 tileOrigin = int2(floor(groupOriginCoarse)) - int2(1, 1);
        if (linearLocalIndex < 64u) {
            const int2 coarseTexel = tileOrigin + int2(int(linearLocalIndex & 7u), int(linearLocalIndex >> 3u));
            tileExtendedElevation[linearLocalIndex] =
                sampleGridTexelNearest(sourceElevationTexture, coarseTexel, mesoEvolutionCoarseDimension).x -
                sampleGridTexelNearest(referenceCoarseElevationTexture, coarseTexel, mesoEvolutionCoarseDimension).x;
        }
        GroupMemoryBarrierWithGroupSync();
        if (dispatchThreadIdentifier.x < gridDimension && dispatchThreadIdentifier.y < gridDimension) {
            prefilteredScalar =
                evaluateSharedCoarseDeltaCubic8x8(float2(dispatchThreadIdentifier.xy) * coarseScale, tileOrigin);
        }
    }

    const bool usePerCellWeightMaps =
        (extendedUniforms.worldOriginAndPlanetaryFlags.z > 0.5) &&
        (extendedUniforms.planetaryExtendedModulators.x > 0.5);
    const float2 operatorWeightsCoordinate = computeOperatorWeightsTextureCoordinate(
        dispatchThreadIdentifier.xy, gridDimension, extendedUniforms.cellSpacingDomainWeightAndFlags.y);
    const float4 operatorWeightsB =
        usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float perCellUpsampleWeight = (passMode == 2u) ? operatorWeightsB.y : operatorWeightsB.w;
    const float effectiveUpsampleWeight = resolveEffectivePlanetaryOperatorWeight(
        extendedUniforms.cellSpacingDomainWeightAndFlags.z, perCellUpsampleWeight, usePerCellWeightMaps);

    executeMesoExtendedUpsampleWithCachedCoarse(
        sourceSurfaceMaterialTexture, sourceExtendedStateTexture, sourceTransientFlowTexture,
        referenceFineElevationTexture, referenceFineMaterialTexture, referenceFineExtendedStateTexture,
        destinationElevationTexture, destinationSurfaceMaterialTexture, destinationExtendedStateTexture, passMode,
        dispatchThreadIdentifier.xy, gridDimension, hasPriorExtendedState, prefilteredScalar, effectiveUpsampleWeight,
        extendedUniforms);
}

void executeLandslideSectorSearchSingleWorkgroup(uint3 groupThreadIdentifier, uint gridDimension) {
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
        const float scoreHigh = f16tof32(f32tof16(bestCandidate.x));
        const float angleHigh = f16tof32(f32tof16(bestCandidate.w));
        destinationTransientFlowTexture.Store(uint2(linearLocalIndex, 0u),
                                              float4(scoreHigh, bestCandidate.y, bestCandidate.z, angleHigh));
        destinationTransientFlowTexture.Store(
            uint2(linearLocalIndex, 1u), float4(bestCandidate.x - scoreHigh, bestCandidate.w - angleHigh, 0.0, 0.0));
    }
}

void executeLandslideNucleationPass(uint3 dispatchThreadIdentifier, uint3 groupThreadIdentifier,
                                    uint3 groupIdentifier, uint gridDimension) {
    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const bool isPlanetarySeed = (extendedUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    if (isPlanetarySeed) {
        static const float landslideWorldCellSpanMeters = 2800.0;
        const float cellSpacingMeters = extendedUniforms.cellSpacingDomainWeightAndFlags.x;
        const float domainSpanMeters = extendedUniforms.cellSpacingDomainWeightAndFlags.y;
        if (16.0 * cellSpacingMeters < landslideWorldCellSpanMeters) {
            // Hoist the 4x4 planetary 2,800 m lattice cell candidate search ONCE per 16x16 workgroup (16 vs 2,304).
            const float2 groupOriginHorizontal = texelCoordinateToWorldHorizontal(
                groupIdentifier.xy * 16u, gridDimension, domainSpanMeters,
                extendedUniforms.worldOriginAndPlanetaryFlags.xy);
            const int2 groupBaseWorldCell = int2(floor(groupOriginHorizontal / landslideWorldCellSpanMeters));
            const int2 cacheOriginWorldCell = groupBaseWorldCell - int2(1, 1);
            if (linearLocalIndex < 16u) {
                const int2 candidateWorldCell =
                    cacheOriginWorldCell + int2(int(linearLocalIndex & 3u), int(linearLocalIndex >> 2u));
                float2 candidateWorldMeters = float2(0.0, 0.0);
                float2 downslopeUnit = float2(0.0, 0.0);
                const bool active = evaluatePlanetaryWorldLockedLandslideCellCandidate(
                    sourceElevationTexture, sourceSurfaceMaterialTexture, operatorWeightsBTexture,
                    operatorWeightsCTexture, candidateWorldCell, gridDimension, extendedUniforms, candidateWorldMeters,
                    downslopeUnit);
                tileExtendedElevation[linearLocalIndex] = active ? 1.0 : 0.0;
                tileSectorCandidates[linearLocalIndex] =
                    float4(candidateWorldMeters.x, candidateWorldMeters.y, downslopeUnit.x, downslopeUnit.y);
            }
            GroupMemoryBarrierWithGroupSync();
            if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) { return; }
            const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
            const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
                dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters,
                extendedUniforms.worldOriginAndPlanetaryFlags.xy);
            const int2 baseWorldCell = int2(floor(domainHorizontalMeters / landslideWorldCellSpanMeters));
            const float headscarpDropMeters = extendedUniforms.landslideThresholdsAndRunout.y;
            const float headscarpExtentScale = clamp(headscarpDropMeters / 168.0, 0.56, 1.18);
            const float scarLengthMeters = 1080.0 * headscarpExtentScale;
            const float scarHalfWidthMeters = 600.0 * headscarpExtentScale;
            const float maximumInfluenceRadiusSquared =
                (scarLengthMeters + scarHalfWidthMeters) * (scarLengthMeters + scarHalfWidthMeters);
            const uint triggerSeed =
                extendedUniforms.passModeDimensionIterationAndSeed.w ^ extendedUniforms.landslideSeedAndCounts.x;
            float totalExcavatedMeters = 0.0;
            float2 selectedRunoutDirection = float2(0.0, 0.0);
            [unroll]
            for (int offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
                [unroll]
                for (int offsetEast = -1; offsetEast <= 1; ++offsetEast) {
                    const int2 worldCell = baseWorldCell + int2(offsetEast, offsetSouth);
                    const int2 localCacheOffset = worldCell - cacheOriginWorldCell;
                    if (localCacheOffset.x < 0 || localCacheOffset.x > 3 || localCacheOffset.y < 0 ||
                        localCacheOffset.y > 3) {
                        continue;
                    }
                    const uint cacheIndex = uint(localCacheOffset.y * 4 + localCacheOffset.x);
                    if (tileExtendedElevation[cacheIndex] < 0.5) { continue; }
                    const float4 cachedCandidate = tileSectorCandidates[cacheIndex];
                    const float2 offsetToCandidate = domainHorizontalMeters - cachedCandidate.xy;
                    if (dot(offsetToCandidate, offsetToCandidate) > maximumInfluenceRadiusSquared) { continue; }
                    const uint cellScarSeed =
                        triggerSeed ^ (uint(worldCell.x) * 73856093u) ^ (uint(worldCell.y) * 19349663u);
                    const float carvedMeters = evaluateArcuateHeadscarpCarveMeters(
                        domainHorizontalMeters, cachedCandidate.xy, cachedCandidate.zw, headscarpDropMeters,
                        scarLengthMeters, scarHalfWidthMeters, cellScarSeed);
                    if (carvedMeters > totalExcavatedMeters) {
                        totalExcavatedMeters = carvedMeters;
                        selectedRunoutDirection = cachedCandidate.zw;
                    }
                }
            }
            const bool usePerCellWeightMaps = (extendedUniforms.planetaryExtendedModulators.x > 0.5);
            const float2 operatorWeightsCoordinate = computeOperatorWeightsTextureCoordinate(
                dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters);
            const float4 operatorWeightsB =
                usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                                     : float4(1.0, 1.0, 1.0, 1.0);
            const float effectiveMassWastingWeight = resolveEffectivePlanetaryOperatorWeight(
                extendedUniforms.cellSpacingDomainWeightAndFlags.z, operatorWeightsB.w, usePerCellWeightMaps);
            commitPlanetaryLandslideExcavation(
                dispatchThreadIdentifier.xy,
                sampleGridTexelNearest(sourceElevationTexture, centerTexel, gridDimension).x,
                sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension),
                sampleGridTexelNearest(sourceExtendedStateTexture, centerTexel, gridDimension), totalExcavatedMeters,
                selectedRunoutDirection, effectiveMassWastingWeight,
                computeGridEdgeFade(dispatchThreadIdentifier.xy, gridDimension, 0.46, 0.495),
                destinationElevationTexture, destinationSurfaceMaterialTexture, destinationExtendedStateTexture,
                destinationTransientFlowTexture);
            return;
        }
        if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) { return; }
        const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
        const bool usePerCellWeightMaps = (extendedUniforms.planetaryExtendedModulators.x > 0.5);
        const float2 operatorWeightsCoordinate = computeOperatorWeightsTextureCoordinate(
            dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters);
        const float4 operatorWeightsB =
            usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                                 : float4(1.0, 1.0, 1.0, 1.0);
        const float effectiveMassWastingWeight = resolveEffectivePlanetaryOperatorWeight(
            extendedUniforms.cellSpacingDomainWeightAndFlags.z, operatorWeightsB.w, usePerCellWeightMaps);
        evaluatePlanetaryWorldLockedLandslideExcavation(
            sourceElevationTexture, sourceSurfaceMaterialTexture, operatorWeightsBTexture, operatorWeightsCTexture,
            dispatchThreadIdentifier.xy, gridDimension,
            sampleGridTexelNearest(sourceElevationTexture, centerTexel, gridDimension).x,
            sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension),
            sampleGridTexelNearest(sourceExtendedStateTexture, centerTexel, gridDimension), effectiveMassWastingWeight,
            extendedUniforms, destinationElevationTexture, destinationSurfaceMaterialTexture,
            destinationExtendedStateTexture, destinationTransientFlowTexture);
        return;
    }

    // Non-planetary mode reads the 3 global sector winners computed once by passMode == 9u (1,024x fewer searches).
    if (linearLocalIndex < 3u) {
        const float4 winnerHigh =
            sampleGridTexelNearest(sourceTransientFlowTexture, int2(int(linearLocalIndex), 0), gridDimension);
        const float4 winnerLow =
            sampleGridTexelNearest(sourceTransientFlowTexture, int2(int(linearLocalIndex), 1), gridDimension);
        tileSectorWinners[linearLocalIndex] =
            float4(winnerHigh.x + winnerLow.x, winnerHigh.y, winnerHigh.z, winnerHigh.w + winnerLow.y);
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
        executeTiledExtendedUpsamplePass(dispatchThreadIdentifier, groupThreadIdentifier, groupIdentifier, passMode,
                                         gridDimension, hasPriorExtendedState);
        return;
    }
    if (passMode == 9u) {
        executeLandslideSectorSearchSingleWorkgroup(groupThreadIdentifier, gridDimension);
        return;
    }
    if (passMode == 4u) {
        executeLandslideNucleationPass(dispatchThreadIdentifier, groupThreadIdentifier, groupIdentifier, gridDimension);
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
    const bool isPlanetarySeed = (extendedUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const bool usePerCellWeightMaps = isPlanetarySeed && (extendedUniforms.planetaryExtendedModulators.x > 0.5);
    const float2 operatorWeightsCoordinate =
        computeOperatorWeightsTextureCoordinate(dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters);
    const float4 operatorWeightsA =
        usePerCellWeightMaps ? operatorWeightsATexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsB =
        usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsC =
        usePerCellWeightMaps ? operatorWeightsCTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);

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
            const float effectiveEffusiveWeight = resolveEffectivePlanetaryOperatorWeight(
                extendedUniforms.cellSpacingDomainWeightAndFlags.z, operatorWeightsB.y, usePerCellWeightMaps);
            commitCellularEffusiveStep(destinationElevationTexture, destinationSurfaceMaterialTexture,
                                       destinationExtendedStateTexture, destinationTransientFlowTexture,
                                       dispatchThreadIdentifier.xy, domainHorizontalMeters, baselineCoarseElevation,
                                       centerMaterial, centerExtended, centerTransient, remainingDepth, incomingDepth,
                                       incomingHeat, tileExtendedFlowTemperature[centerShared],
                                       effectiveEffusiveWeight, edgeBorderFade, isFinalCoarseStep, extendedUniforms);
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
        const float localSolubleModulated =
            saturate(operatorWeightsB.z * (0.85 + 0.15 * operatorWeightsA.x) * (1.0 + 0.25 * operatorWeightsC.w));
        const float effectiveSolubleWeight = resolveEffectivePlanetaryOperatorWeight(
            extendedUniforms.cellSpacingDomainWeightAndFlags.z, localSolubleModulated, usePerCellWeightMaps);
        executeKarstModeAndCommit(dispatchThreadIdentifier.xy, domainHorizontalMeters, centerElevation, centerMaterial,
                                  centerExtended, centerTransient, gradientEastSouth, localSlopeMagnitude,
                                  0.25 * (eastElevation + westElevation + southElevation + northElevation),
                                  effectiveSolubleWeight, edgeBorderFade, isFineLevel, extendedUniforms,
                                  destinationElevationTexture, destinationSurfaceMaterialTexture,
                                  destinationExtendedStateTexture, destinationTransientFlowTexture);
        return;
    }
    const float localExfoliationWeight =
        usePerCellWeightMaps ? operatorWeightsC.x : extendedUniforms.exfoliationStrengthSpacingAndHardness.x;
    const float localCryoMoraineWeight =
        usePerCellWeightMaps ? operatorWeightsC.y : extendedUniforms.cryogenicElevationAndStrengths.y;
    executeFreezeThawAndExfoliationMode(referenceCoarseElevationTexture, referenceFineElevationTexture,
                                        sourceTransientFlowTexture, destinationElevationTexture,
                                        destinationSurfaceMaterialTexture, destinationExtendedStateTexture,
                                        destinationTransientFlowTexture, dispatchThreadIdentifier.xy, centerTexel,
                                        gridDimension, cellSpacingMeters, domainHorizontalMeters, centerElevation,
                                        centerMaterial, centerExtended, centerTransient, localSlopeMagnitude,
                                        localExfoliationWeight, localCryoMoraineWeight, usePerCellWeightMaps,
                                        edgeBorderFade, isFineLevel, extendedUniforms);
}
