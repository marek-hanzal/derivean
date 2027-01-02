// Copies baked MesoSurfaceEvolutionPipeline outputs into one target layer of the 2x2 LiveMesoSurfaceTilePool
// Texture2DArray cache, removing the fixed +12,000 m planetary elevation bias back to exact signed planetary meters
// and writing a compact 64x64 signed elevation buffer for asynchronous CPU readback. Strictly <= 250 lines.
// NOTE: SDL3 GPU binds RWTexture2DArray with .layer = slotIndex as a 1-slice view, so stores always target slice 0u.
#include "meso-evolution/MesoEvolutionTypes.slang"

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
RWTexture2DArray<float> destinationElevationArray : register(u0, space1);
RWTexture2DArray<float> destinationElevationDeltaArray : register(u1, space1);
RWTexture2DArray<float> destinationWaterArray : register(u2, space1);
RWTexture2DArray<float4> destinationPrimaryMasksArray : register(u3, space1);
RWTexture2DArray<float4> destinationSecondaryMasksArray : register(u4, space1);
RWTexture2DArray<float4> destinationTertiaryMasksArray : register(u5, space1);
RWStructuredBuffer<float4> destinationReadbackElevationBuffer : register(u6, space1);
ConstantBuffer<MesoTileSlotFinalizeUniforms> finalizeSlotUniforms : register(b0, space2);
#else
ConstantBuffer<MesoTileSlotFinalizeUniforms> finalizeSlotUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceWaterSurfaceTexture;
Sampler2D sourcePrimaryMasksTexture;
Sampler2D sourceSecondaryMasksTexture;
Sampler2D sourceTertiaryMasksTexture;
Sampler2D sourceUpsampledSeedElevationTexture;
RWTexture2DArray<float> destinationElevationArray;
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

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = finalizeSlotUniforms.modeAndDimensions.x;
    const uint destinationDimension = finalizeSlotUniforms.modeAndDimensions.y;
    const uint sourceDimension = finalizeSlotUniforms.modeAndDimensions.z;
    const float elevationBiasMeters = finalizeSlotUniforms.elevationBiasAndFlags.x;
    const bool hasStandingWater = (finalizeSlotUniforms.elevationBiasAndFlags.y > 0.5);

    // Mode 2: 64x64 exact 100%-coverage conservative delta & signed elevation envelope (float4: minDelta, centerDelta,
    // maxDelta, centerSignedElevation; 64 KiB/tile). Dispatched as (64, 64, 1) workgroups of 8x8 threads so every
    // 32x32 = 1,024 source texel block is reduced exhaustively (zero strided sample skipping!).
    if (passMode == 2u) {
        if (groupIdentifier.x >= destinationDimension || groupIdentifier.y >= destinationDimension) {
            return;
        }
        const uint blockSize = max(sourceDimension / max(destinationDimension, 1u), 1u);
        const uint subSpan = max((blockSize + 7u) / 8u, 1u);
        const int2 blockOrigin = int2(groupIdentifier.xy * blockSize);
        const int2 blockEnd = min(blockOrigin + int2(int(blockSize), int(blockSize)),
                                  int2(int(sourceDimension), int(sourceDimension)));
        const int2 threadOrigin = blockOrigin + int2(groupThreadIdentifier.xy * subSpan);
        float threadMinimumDelta = 1.0e30;
        float threadMaximumDelta = -1.0e30;
        for (uint offsetY = 0u; offsetY < subSpan; ++offsetY) {
            const int sampleY = threadOrigin.y + int(offsetY);
            if (sampleY >= blockEnd.y) {
                continue;
            }
            for (uint offsetX = 0u; offsetX < subSpan; ++offsetX) {
                const int sampleX = threadOrigin.x + int(offsetX);
                if (sampleX >= blockEnd.x) {
                    continue;
                }
                const int2 probeTexel = int2(sampleX, sampleY);
                const float sampleBiased = sampleGridTexelNearest(sourceElevationTexture, probeTexel, sourceDimension).x;
                const float sampleSeed =
                    sampleGridTexelNearest(sourceUpsampledSeedElevationTexture, probeTexel, sourceDimension).x;
                const float sampleDelta = sampleBiased - sampleSeed;
                threadMinimumDelta = min(threadMinimumDelta, sampleDelta);
                threadMaximumDelta = max(threadMaximumDelta, sampleDelta);
            }
        }
        const uint linearLocalIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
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
            const float centerBiased =
                sampleGridTexelNearest(sourceElevationTexture, centerSourceTexel, sourceDimension).x;
            const float centerSeed =
                sampleGridTexelNearest(sourceUpsampledSeedElevationTexture, centerSourceTexel, sourceDimension).x;
            const float centerSignedElevation = centerBiased - elevationBiasMeters;
            const float centerDeltaMeters = centerBiased - centerSeed;
            const float reducedMinimumDelta = min(tileReadbackMinimumDelta[0], centerDeltaMeters);
            const float reducedMaximumDelta = max(tileReadbackMaximumDelta[0], centerDeltaMeters);
            const uint linearIndex = groupIdentifier.y * destinationDimension + groupIdentifier.x;
            destinationReadbackElevationBuffer[linearIndex] =
                float4(reducedMinimumDelta, centerDeltaMeters, reducedMaximumDelta, centerSignedElevation);
        }
        return;
    }

    if (threadIdentifier.x >= destinationDimension || threadIdentifier.y >= destinationDimension) {
        return;
    }

    // Mode 0: Copy full-resolution 2048x2048 signed elevation & pure Meso delta (evolved - upsampledSeed) into slot.
    if (passMode == 0u) {
        const float biasedElevation =
            sampleGridTexelNearest(sourceElevationTexture, int2(threadIdentifier.xy), sourceDimension).x;
        const float biasedSeedElevation =
            sampleGridTexelNearest(sourceUpsampledSeedElevationTexture, int2(threadIdentifier.xy), sourceDimension).x;
        destinationElevationArray[uint3(threadIdentifier.xy, 0u)] = biasedElevation - elevationBiasMeters;
        destinationElevationDeltaArray[uint3(threadIdentifier.xy, 0u)] = biasedElevation - biasedSeedElevation;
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
                if (biasedWater > 0.5) {
                    waterSum += (biasedWater - elevationBiasMeters);
                    validWaterCount += 1.0;
                }
            }
            primarySum += sampleGridTexelNearest(sourcePrimaryMasksTexture, probe, sourceDimension);
            secondarySum += sampleGridTexelNearest(sourceSecondaryMasksTexture, probe, sourceDimension);
            tertiarySum += sampleGridTexelNearest(sourceTertiaryMasksTexture, probe, sourceDimension);
        }
    }

    const float signedWaterElevation =
        (validWaterCount > 0.5) ? (waterSum / validWaterCount) : liveMesoDryWaterSurfaceSentinelMeters;
    destinationWaterArray[uint3(threadIdentifier.xy, 0u)] = signedWaterElevation;
    destinationPrimaryMasksArray[uint3(threadIdentifier.xy, 0u)] = saturate(primarySum * 0.25);
    destinationSecondaryMasksArray[uint3(threadIdentifier.xy, 0u)] = max(secondarySum * 0.25, float4(0.0, 0.0, 0.0, 0.0));
    destinationTertiaryMasksArray[uint3(threadIdentifier.xy, 0u)] = saturate(tertiarySum * 0.25);
}
