// Copies baked MesoSurfaceEvolutionPipeline outputs into one target layer of the 2x2 LiveMesoSurfaceTilePool
// Texture2DArray cache using strict zero-mean high-pass elevation separation (2048x2048 -> 128x128 in-place 2-pass
// separable Gaussian blur R_macro ~ 202 m -> C^2 cubic B-spline subtraction + C^2 +-20 m soft clamp), 1024x1024
// water/physical masks, and 64x64 zero-mean delta envelope for async CPU readback. Strictly <= 250 lines.
// NOTE: SDL3 GPU binds RWTexture2DArray with .layer = slotIndex as a 1-slice view, so stores always target slice 0u.
#include "meso-evolution/MesoEvolutionTypes.slang"
#include "meso-evolution/MesoZeroMeanSeparationHelpers.slang"

struct MesoTileSlotFinalizeUniforms {
    uint4 modeAndDimensions;
    float4 elevationBiasAndFlags;
};

#ifdef DERIVEAN_DXIL
Sampler2D sourceElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D sourceWaterSurfaceTexture : register(t1, space0) : register(s1, space0);
Sampler2D sourcePrimaryMasksTexture : register(t2, space0) : register(s2, space0);
Sampler2D sourceSecondaryMasksTexture : register(t3, space0) : register(s3, space0);
Sampler2D sourceTertiaryMasksTexture : register(t4, space0) : register(s4, space0);
Sampler2D sourceUpsampledSeedElevationTexture : register(t5, space0) : register(s5, space0);
RWTexture2DArray<float> destinationElevationDeltaArray : register(u0, space1);
RWTexture2DArray<float> destinationWaterArray : register(u1, space1);
RWTexture2DArray<float4> destinationPrimaryMasksArray : register(u2, space1);
RWTexture2DArray<float4> destinationSecondaryMasksArray : register(u3, space1);
RWTexture2DArray<float4> destinationTertiaryMasksArray : register(u4, space1);
RWStructuredBuffer<float4> destinationReadbackElevationBuffer : register(u5, space1);
ConstantBuffer<MesoTileSlotFinalizeUniforms> finalizeSlotUniforms : register(b0, space2);
#else
ConstantBuffer<MesoTileSlotFinalizeUniforms> finalizeSlotUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceWaterSurfaceTexture;
Sampler2D sourcePrimaryMasksTexture;
Sampler2D sourceSecondaryMasksTexture;
Sampler2D sourceTertiaryMasksTexture;
Sampler2D sourceUpsampledSeedElevationTexture;
RWTexture2DArray<float> destinationElevationDeltaArray;
RWTexture2DArray<float> destinationWaterArray;
RWTexture2DArray<float4> destinationPrimaryMasksArray;
RWTexture2DArray<float4> destinationSecondaryMasksArray;
RWTexture2DArray<float4> destinationTertiaryMasksArray;
RWStructuredBuffer<float4> destinationReadbackElevationBuffer;
#endif

static const float liveMesoDryWaterSurfaceSentinelMeters = -1.0e5;

groupshared float tileReadbackMinimumDelta[64];
groupshared float tileReadbackMaximumDelta[64];
groupshared float sharedMacroBlurLineFirst[128];
groupshared float sharedMacroBlurLineSecond[128];
groupshared float4 sharedReadbackBlockMacroMeans;

float convolveMacroBlurLineElement(bool selectSecondLine, int elementIndex) {
    const int maximumIndex = int(liveMesoCoarseMacroGridDimension - 1u);
    float accumulatedSum =
        (selectSecondLine ? sharedMacroBlurLineSecond[elementIndex] : sharedMacroBlurLineFirst[elementIndex]) *
        liveMesoMacroGaussianWeights[0];
    [unroll]
    for (int tapOffset = 1; tapOffset <= 6; ++tapOffset) {
        const int negativeIndex = max(elementIndex - tapOffset, 0);
        const int positiveIndex = min(elementIndex + tapOffset, maximumIndex);
        const float pairSum =
            selectSecondLine ? (sharedMacroBlurLineSecond[negativeIndex] + sharedMacroBlurLineSecond[positiveIndex])
                             : (sharedMacroBlurLineFirst[negativeIndex] + sharedMacroBlurLineFirst[positiveIndex]);
        accumulatedSum += pairSum * liveMesoMacroGaussianWeights[tapOffset];
    }
    return accumulatedSum;
}

float sampleRawEvolutionDeltaMeters(int2 probeTexel, uint sourceDimension) {
    return sampleGridTexelNearest(sourceElevationTexture, probeTexel, sourceDimension).x -
           sampleGridTexelNearest(sourceUpsampledSeedElevationTexture, probeTexel, sourceDimension).x;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = finalizeSlotUniforms.modeAndDimensions.x;
    const uint destinationDimension = finalizeSlotUniforms.modeAndDimensions.y;
    const uint sourceDimension = finalizeSlotUniforms.modeAndDimensions.z;
    const float elevationBiasMeters = finalizeSlotUniforms.elevationBiasAndFlags.x;
    const bool hasStandingWater = (finalizeSlotUniforms.elevationBiasAndFlags.y > 0.5);
    const uint linearLocalIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    // Mode 3: Exhaustive 100%-coverage box downsample of raw (evolved - seed) into 128x128 packed 64x64 float4 buffer.
    if (passMode == 3u) {
        if (groupIdentifier.x >= liveMesoCoarseMacroPackedSide || groupIdentifier.y >= liveMesoCoarseMacroPackedSide) { return; }
        const uint blockSize = max(sourceDimension / liveMesoCoarseMacroPackedSide, 1u);
        const uint quadrantSize = max(blockSize / 2u, 1u);
        const uint subSpan = max((quadrantSize + 3u) / 4u, 1u);
        const uint quadrantEast = groupThreadIdentifier.x >> 2u;
        const uint quadrantSouth = groupThreadIdentifier.y >> 2u;
        const int2 quadrantOrigin = int2(groupIdentifier.xy * blockSize + uint2(quadrantEast, quadrantSouth) * quadrantSize);
        const int2 quadrantEnd = min(quadrantOrigin + int2(int(quadrantSize), int(quadrantSize)), int2(int(sourceDimension), int(sourceDimension)));
        const int2 threadOrigin = quadrantOrigin + int2((groupThreadIdentifier.xy & 3u) * subSpan);
        float threadDeltaSum = 0.0;
        float threadSampleCount = 0.0;
        for (uint offsetY = 0u; offsetY < subSpan; ++offsetY) {
            const int sampleY = threadOrigin.y + int(offsetY);
            if (sampleY >= quadrantEnd.y) { continue; }
            for (uint offsetX = 0u; offsetX < subSpan; ++offsetX) {
                const int sampleX = threadOrigin.x + int(offsetX);
                if (sampleX >= quadrantEnd.x) { continue; }
                threadDeltaSum += sampleRawEvolutionDeltaMeters(int2(sampleX, sampleY), sourceDimension);
                threadSampleCount += 1.0;
            }
        }
        const uint quadrantSlot =
            (quadrantSouth * 2u + quadrantEast) * 16u + (groupThreadIdentifier.y & 3u) * 4u + (groupThreadIdentifier.x & 3u);
        tileReadbackMinimumDelta[quadrantSlot] = threadDeltaSum;
        tileReadbackMaximumDelta[quadrantSlot] = threadSampleCount;
        GroupMemoryBarrierWithGroupSync();
        if (linearLocalIndex == 0u) {
            float quadrantMeans[4];
            [unroll]
            for (uint quadrant = 0u; quadrant < 4u; ++quadrant) {
                float totalDelta = 0.0;
                float totalCount = 0.0;
                [unroll]
                for (uint entry = 0u; entry < 16u; ++entry) {
                    totalDelta += tileReadbackMinimumDelta[quadrant * 16u + entry];
                    totalCount += tileReadbackMaximumDelta[quadrant * 16u + entry];
                }
                quadrantMeans[quadrant] = totalDelta / max(totalCount, 1.0);
            }
            destinationReadbackElevationBuffer[groupIdentifier.y * liveMesoCoarseMacroPackedSide + groupIdentifier.x] =
                float4(quadrantMeans[0], quadrantMeans[1], quadrantMeans[2], quadrantMeans[3]);
        }
        return;
    }

    // Modes 4 (horizontal) & 5 (vertical): In-place 13-tap separable Gaussian blur (sigma = 2.05 cells ~ 193 m).
    if (passMode == 4u || passMode == 5u) {
        const uint linePairIndex = groupIdentifier.x;
        if (linePairIndex >= liveMesoCoarseMacroPackedSide) { return; }
        const bool isHorizontal = (passMode == 4u);
        const uint bufferIndex = isHorizontal ? (linePairIndex * liveMesoCoarseMacroPackedSide + linearLocalIndex)
                                              : (linearLocalIndex * liveMesoCoarseMacroPackedSide + linePairIndex);
        const float4 packedCell = destinationReadbackElevationBuffer[bufferIndex];
        sharedMacroBlurLineFirst[linearLocalIndex * 2u + 0u] = packedCell.x;
        sharedMacroBlurLineFirst[linearLocalIndex * 2u + 1u] = isHorizontal ? packedCell.y : packedCell.z;
        sharedMacroBlurLineSecond[linearLocalIndex * 2u + 0u] = isHorizontal ? packedCell.z : packedCell.y;
        sharedMacroBlurLineSecond[linearLocalIndex * 2u + 1u] = packedCell.w;
        GroupMemoryBarrierWithGroupSync();
        const int evenCoordinate = int(linearLocalIndex * 2u);
        const float firstEven = convolveMacroBlurLineElement(false, evenCoordinate);
        const float firstOdd = convolveMacroBlurLineElement(false, evenCoordinate + 1);
        const float secondEven = convolveMacroBlurLineElement(true, evenCoordinate);
        const float secondOdd = convolveMacroBlurLineElement(true, evenCoordinate + 1);
        destinationReadbackElevationBuffer[bufferIndex] =
            isHorizontal ? float4(firstEven, firstOdd, secondEven, secondOdd)
                         : float4(firstEven, secondEven, firstOdd, secondOdd);
        return;
    }

    // Mode 2: 64x64 exact 100%-coverage conservative zero-mean delta & signed elevation envelope (64 KiB/tile).
    if (passMode == 2u) {
        if (groupIdentifier.x >= destinationDimension || groupIdentifier.y >= destinationDimension) { return; }
        const uint linearIndex = groupIdentifier.y * destinationDimension + groupIdentifier.x;
        if (linearLocalIndex == 0u) { sharedReadbackBlockMacroMeans = destinationReadbackElevationBuffer[linearIndex]; }
        GroupMemoryBarrierWithGroupSync();
        const float4 blockMacroMeans = sharedReadbackBlockMacroMeans;
        const uint blockSize = max(sourceDimension / max(destinationDimension, 1u), 1u);
        const uint subSpan = max((blockSize + 7u) / 8u, 1u);
        const int2 blockOrigin = int2(groupIdentifier.xy * blockSize);
        const int2 blockEnd = min(blockOrigin + int2(int(blockSize), int(blockSize)), int2(int(sourceDimension), int(sourceDimension)));
        const int2 threadOrigin = blockOrigin + int2(groupThreadIdentifier.xy * subSpan);
        float threadMinimumDelta = 1.0e30;
        float threadMaximumDelta = -1.0e30;
        for (uint offsetY = 0u; offsetY < subSpan; ++offsetY) {
            const int sampleY = threadOrigin.y + int(offsetY);
            if (sampleY >= blockEnd.y) { continue; }
            for (uint offsetX = 0u; offsetX < subSpan; ++offsetX) {
                const int sampleX = threadOrigin.x + int(offsetX);
                if (sampleX >= blockEnd.x) { continue; }
                const int2 probeTexel = int2(sampleX, sampleY);
                const float rawDelta = sampleRawEvolutionDeltaMeters(probeTexel, sourceDimension);
                const float localMean = interpolateLocalBlockMacroMean(blockMacroMeans, probeTexel - blockOrigin, blockSize);
                const float sampleDelta = applyZeroMeanSoftClampMeters(rawDelta - localMean);
                threadMinimumDelta = min(threadMinimumDelta, sampleDelta);
                threadMaximumDelta = max(threadMaximumDelta, sampleDelta);
            }
        }
        tileReadbackMinimumDelta[linearLocalIndex] = threadMinimumDelta;
        tileReadbackMaximumDelta[linearLocalIndex] = threadMaximumDelta;
        GroupMemoryBarrierWithGroupSync();
        [unroll]
        for (uint stride = 32u; stride > 0u; stride >>= 1u) {
            if (linearLocalIndex < stride) {
                tileReadbackMinimumDelta[linearLocalIndex] =
                    min(tileReadbackMinimumDelta[linearLocalIndex], tileReadbackMinimumDelta[linearLocalIndex + stride]);
                tileReadbackMaximumDelta[linearLocalIndex] =
                    max(tileReadbackMaximumDelta[linearLocalIndex], tileReadbackMaximumDelta[linearLocalIndex + stride]);
            }
            GroupMemoryBarrierWithGroupSync();
        }
        if (linearLocalIndex == 0u) {
            const float coordinateScale = float(sourceDimension - 1u) / max(float(destinationDimension - 1u), 1.0);
            const int2 centerSourceTexel = int2(round(float2(groupIdentifier.xy) * coordinateScale));
            const float centerSeed = sampleGridTexelNearest(sourceUpsampledSeedElevationTexture, centerSourceTexel, sourceDimension).x;
            const float centerLocalMean = interpolateLocalBlockMacroMean(blockMacroMeans, centerSourceTexel - blockOrigin, blockSize);
            const float centerDeltaMeters =
                applyZeroMeanSoftClampMeters(sampleRawEvolutionDeltaMeters(centerSourceTexel, sourceDimension) - centerLocalMean);
            const float centerSignedElevation = (centerSeed - elevationBiasMeters) + centerDeltaMeters;
            destinationReadbackElevationBuffer[linearIndex] =
                float4(min(tileReadbackMinimumDelta[0], centerDeltaMeters), centerDeltaMeters,
                       max(tileReadbackMaximumDelta[0], centerDeltaMeters), centerSignedElevation);
        }
        return;
    }

    if (threadIdentifier.x >= destinationDimension || threadIdentifier.y >= destinationDimension) { return; }

    // Mode 0: Write 2048x2048 strictly zero-mean high-pass Meso delta with C^2 soft physical clamp (+-20 m).
    if (passMode == 0u) {
        const float rawDeltaMeters = sampleRawEvolutionDeltaMeters(int2(threadIdentifier.xy), sourceDimension);
        const float localMacroMeanMeters =
            sampleCoarseMacroMeanCubicBSpline(destinationReadbackElevationBuffer, float2(threadIdentifier.xy), sourceDimension);
        destinationElevationDeltaArray[uint3(threadIdentifier.xy, 0u)] =
            applyZeroMeanSoftClampMeters(rawDeltaMeters - localMacroMeanMeters);
        return;
    }

    // Mode 1: 2x2 box-filter 2048x2048 water surface & 3 physical mask textures into 1024x1024 slot layer.
    const int2 baseTexel = int2(threadIdentifier.xy) * 2;
    float waterSum = 0.0;
    float validWaterCount = 0.0;
    float4 primarySum = float4(0.0, 0.0, 0.0, 0.0);
    float4 secondarySum = float4(0.0, 0.0, 0.0, 0.0);
    float4 tertiarySum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (int offsetY = 0; offsetY < 2; ++offsetY) {
        [unroll]
        for (int offsetX = 0; offsetX < 2; ++offsetX) {
            const int2 probe = baseTexel + int2(offsetX, offsetY);
            if (hasStandingWater) {
                const float biasedWater = sampleGridTexelNearest(sourceWaterSurfaceTexture, probe, sourceDimension).x;
                if (biasedWater > 0.5) { waterSum += (biasedWater - elevationBiasMeters); validWaterCount += 1.0; }
            }
            primarySum += sampleGridTexelNearest(sourcePrimaryMasksTexture, probe, sourceDimension);
            secondarySum += sampleGridTexelNearest(sourceSecondaryMasksTexture, probe, sourceDimension);
            tertiarySum += sampleGridTexelNearest(sourceTertiaryMasksTexture, probe, sourceDimension);
        }
    }
    destinationWaterArray[uint3(threadIdentifier.xy, 0u)] =
        (validWaterCount > 0.5) ? (waterSum / validWaterCount) : liveMesoDryWaterSurfaceSentinelMeters;
    destinationPrimaryMasksArray[uint3(threadIdentifier.xy, 0u)] = saturate(primarySum * 0.25);
    destinationSecondaryMasksArray[uint3(threadIdentifier.xy, 0u)] = max(secondarySum * 0.25, float4(0.0, 0.0, 0.0, 0.0));
    destinationTertiaryMasksArray[uint3(threadIdentifier.xy, 0u)] = saturate(tertiarySum * 0.25);
}
