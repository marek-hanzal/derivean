#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Shared-memory tiled 13-tap overlapping box downsample pyramid compute pass with Karis partial-average
// firefly suppression on pass 0 (Jiménez 2014; Karis 2013, see docs/credits.md).
// Each 8x8 workgroup cooperatively caches 10x10 even-offset and 9x9 inner-diagonal bilinear taps
// (181 taps instead of 832 -> 4.6x fewer texture reads and soft-knee evaluations).
#ifdef DERIVEAN_DXIL
Sampler2D sourceTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer eyeAdaptationStateBuffer : register(t1, space0);
WTexture2D<float4> destinationTexture : register(u0, space1);
ConstantBuffer<DualKawaseDownsampleUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<DualKawaseDownsampleUniforms> uniforms;
[[vk::binding(0, 0)]] Sampler2D sourceTexture;
[[vk::binding(1, 0)]] StructuredBuffer<EyeAdaptationStateRecord> eyeAdaptationStateBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> destinationTexture;
#endif

groupshared float3 sharedEvenTaps[10][10];
groupshared float3 sharedOddTaps[9][9];

float resolveDownsampleExposureScale() {
    const float manualExposureScale = uniforms.exposureParameters.x > 0.0 ? uniforms.exposureParameters.x : 1.0;
    if (uniforms.destinationDimensionsAndFlags.z == 0u) {
        return manualExposureScale;
    }
#ifdef DERIVEAN_DXIL
    const float adaptedExposureScale = asfloat(eyeAdaptationStateBuffer.Load(0u));
#else
    const float adaptedExposureScale = eyeAdaptationStateBuffer[0u].adaptedExposureScale;
#endif
    return (isfinite(adaptedExposureScale) && adaptedExposureScale > 1.0e-4) ? adaptedExposureScale
                                                                             : manualExposureScale;
}

float3 sampleDownsampleTap(float2 textureCoordinate, bool prefilter, float exposureScale) {
    const float3 rawRadiance = sanitizeFilmicRadiance(sourceTexture.SampleLevel(textureCoordinate, 0.0).rgb,
                                                      uniforms.inverseDestinationAndFlags.w);
    if (!prefilter) {
        return rawRadiance;
    }
    const float3 exposedRadiance =
        sanitizeFilmicRadiance(rawRadiance * exposureScale, uniforms.inverseDestinationAndFlags.w);
    return applyPhysicalBloomSoftKnee(exposedRadiance, uniforms.thresholdAndKnee);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const float2 inverseDestination = uniforms.inverseDestinationAndFlags.xy;
    const bool prefilter = uniforms.inverseDestinationAndFlags.z > 0.5;
    const float exposureScale = prefilter ? resolveDownsampleExposureScale() : 1.0;
    const int2 groupOrigin = int2(groupIdentifier.xy * 8u);
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    for (uint sampleIndex = localLinearIndex; sampleIndex < 181u; sampleIndex += 64u) {
        if (sampleIndex < 100u) {
            const uint tapRow = sampleIndex / 10u;
            const uint tapColumn = sampleIndex - tapRow * 10u;
            const float2 textureCoordinate =
                (float2(groupOrigin + int2(int(tapColumn) - 1, int(tapRow) - 1)) + 0.5) * inverseDestination;
            sharedEvenTaps[tapRow][tapColumn] = sampleDownsampleTap(textureCoordinate, prefilter, exposureScale);
        } else {
            const uint oddSampleIndex = sampleIndex - 100u;
            const uint tapRow = oddSampleIndex / 9u;
            const uint tapColumn = oddSampleIndex - tapRow * 9u;
            const float2 textureCoordinate =
                float2(groupOrigin + int2(int(tapColumn), int(tapRow))) * inverseDestination;
            sharedOddTaps[tapRow][tapColumn] = sampleDownsampleTap(textureCoordinate, prefilter, exposureScale);
        }
    }

    GroupMemoryBarrierWithGroupSync();

    if (threadIdentifier.x >= uniforms.destinationDimensionsAndFlags.x ||
        threadIdentifier.y >= uniforms.destinationDimensionsAndFlags.y) {
        return;
    }

    const uint localColumn = groupThreadIdentifier.x;
    const uint localRow = groupThreadIdentifier.y;

    const float3 tapTopLeft = sharedEvenTaps[localRow][localColumn];
    const float3 tapTopCenter = sharedEvenTaps[localRow][localColumn + 1u];
    const float3 tapTopRight = sharedEvenTaps[localRow][localColumn + 2u];

    const float3 tapInnerTopLeft = sharedOddTaps[localRow][localColumn];
    const float3 tapInnerTopRight = sharedOddTaps[localRow][localColumn + 1u];

    const float3 tapMiddleLeft = sharedEvenTaps[localRow + 1u][localColumn];
    const float3 tapCenter = sharedEvenTaps[localRow + 1u][localColumn + 1u];
    const float3 tapMiddleRight = sharedEvenTaps[localRow + 1u][localColumn + 2u];

    const float3 tapInnerBottomLeft = sharedOddTaps[localRow + 1u][localColumn];
    const float3 tapInnerBottomRight = sharedOddTaps[localRow + 1u][localColumn + 1u];

    const float3 tapBottomLeft = sharedEvenTaps[localRow + 2u][localColumn];
    const float3 tapBottomCenter = sharedEvenTaps[localRow + 2u][localColumn + 1u];
    const float3 tapBottomRight = sharedEvenTaps[localRow + 2u][localColumn + 2u];

    float3 result;
    if (prefilter) {
        const float3 groupCenter =
            0.25 * (tapInnerTopLeft + tapInnerTopRight + tapInnerBottomLeft + tapInnerBottomRight);
        const float3 groupTopLeft = 0.25 * (tapTopLeft + tapTopCenter + tapMiddleLeft + tapCenter);
        const float3 groupTopRight = 0.25 * (tapTopCenter + tapTopRight + tapCenter + tapMiddleRight);
        const float3 groupBottomLeft = 0.25 * (tapMiddleLeft + tapCenter + tapBottomLeft + tapBottomCenter);
        const float3 groupBottomRight = 0.25 * (tapCenter + tapMiddleRight + tapBottomCenter + tapBottomRight);

        const float weightCenter = 0.5 * evaluateBloomKarisWeight(groupCenter);
        const float weightTopLeft = 0.125 * evaluateBloomKarisWeight(groupTopLeft);
        const float weightTopRight = 0.125 * evaluateBloomKarisWeight(groupTopRight);
        const float weightBottomLeft = 0.125 * evaluateBloomKarisWeight(groupBottomLeft);
        const float weightBottomRight = 0.125 * evaluateBloomKarisWeight(groupBottomRight);
        const float totalWeight =
            max(weightCenter + weightTopLeft + weightTopRight + weightBottomLeft + weightBottomRight, 1.0e-5);
        result = (groupCenter * weightCenter + groupTopLeft * weightTopLeft + groupTopRight * weightTopRight +
                  groupBottomLeft * weightBottomLeft + groupBottomRight * weightBottomRight) /
                 totalWeight;
    } else {
        result = tapCenter * 0.125 +
                 (tapTopLeft + tapTopRight + tapBottomLeft + tapBottomRight) * 0.03125 +
                 (tapTopCenter + tapMiddleLeft + tapMiddleRight + tapBottomCenter) * 0.0625 +
                 (tapInnerTopLeft + tapInnerTopRight + tapInnerBottomLeft + tapInnerBottomRight) * 0.125;
    }

    destinationTexture.Store(threadIdentifier.xy,
                             float4(sanitizeFilmicRadiance(result, filmicMaximumBloomMipRadiance), 1.0));
}
