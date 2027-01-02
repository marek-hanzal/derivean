#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Shared-memory tiled 13-tap overlapping box downsample pyramid compute pass with Karis partial-average
// firefly suppression on pass 0 (Jiménez 2014; Karis 2013, see docs/credits.md).
// Each 8x8 workgroup cooperatively caches 10x10 even-offset and 9x9 inner-diagonal bilinear taps
// (181 taps instead of 832 -> 4.6x fewer texture reads and soft-knee evaluations).
#ifdef DERIVEAN_DXIL
Sampler2D<half4> sourceTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer eyeAdaptationStateBuffer : register(t1, space0);
WTexture2D<half4> destinationTexture : register(u0, space1);
ConstantBuffer<DualKawaseDownsampleUniforms> uniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<DualKawaseDownsampleUniforms> uniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> sourceTexture;
[[vk::binding(1, 0)]] StructuredBuffer<EyeAdaptationStateRecord> eyeAdaptationStateBuffer;
[[vk::binding(0, 1)]] WTexture2D<half4> destinationTexture;
#endif

groupshared half3 sharedEvenTaps[10][10];
groupshared half3 sharedOddTaps[9][9];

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

half3 sampleDownsampleTapHalf(float2 textureCoordinate, bool prefilter, float exposureScale, half maximumSafeHalf) {
    const float2 clampedTextureCoordinate =
        clamp(textureCoordinate, uniforms.validSourceCoordinateBounds.xy, uniforms.validSourceCoordinateBounds.zw);
    const half3 rawHalf =
        sanitizeHalfRadiance3(sourceTexture.SampleLevel(clampedTextureCoordinate, 0.0).rgb, maximumSafeHalf);
    if (!prefilter) {
        return rawHalf;
    }
    const half3 exposedRadianceHalf =
        sanitizeFilmicRadianceHalf(float3(rawHalf) * exposureScale, float(maximumSafeHalf));
    return applyPhysicalBloomSoftKneeHalf(exposedRadianceHalf, uniforms.thresholdAndKnee);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID, uint3 groupIdentifier : SV_GroupID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const float2 inverseDestination = uniforms.inverseDestinationAndFlags.xy;
    const bool prefilter = uniforms.inverseDestinationAndFlags.z > 0.5;
    const float exposureScale = prefilter ? resolveDownsampleExposureScale() : 1.0;
    const half maximumSafeHalf =
        half(min(max(uniforms.inverseDestinationAndFlags.w, 0.0), filmicMaximumSafeHalfFloatRadiance));
    const int2 groupOrigin = int2(groupIdentifier.xy * 8u);
    const uint localLinearIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    for (uint sampleIndex = localLinearIndex; sampleIndex < 181u; sampleIndex += 64u) {
        if (sampleIndex < 100u) {
            const uint tapRow = sampleIndex / 10u;
            const uint tapColumn = sampleIndex - tapRow * 10u;
            const float2 textureCoordinate =
                (float2(groupOrigin + int2(int(tapColumn) - 1, int(tapRow) - 1)) + 0.5) * inverseDestination;
            sharedEvenTaps[tapRow][tapColumn] =
                sampleDownsampleTapHalf(textureCoordinate, prefilter, exposureScale, maximumSafeHalf);
        } else {
            const uint oddSampleIndex = sampleIndex - 100u;
            const uint tapRow = oddSampleIndex / 9u;
            const uint tapColumn = oddSampleIndex - tapRow * 9u;
            const float2 textureCoordinate =
                float2(groupOrigin + int2(int(tapColumn), int(tapRow))) * inverseDestination;
            sharedOddTaps[tapRow][tapColumn] =
                sampleDownsampleTapHalf(textureCoordinate, prefilter, exposureScale, maximumSafeHalf);
        }
    }

    GroupMemoryBarrierWithGroupSync();

    if (threadIdentifier.x >= uniforms.destinationDimensionsAndFlags.x ||
        threadIdentifier.y >= uniforms.destinationDimensionsAndFlags.y) {
        return;
    }

    const uint localColumn = groupThreadIdentifier.x;
    const uint localRow = groupThreadIdentifier.y;

    const half3 tapTopLeft = sharedEvenTaps[localRow][localColumn];
    const half3 tapTopCenter = sharedEvenTaps[localRow][localColumn + 1u];
    const half3 tapTopRight = sharedEvenTaps[localRow][localColumn + 2u];

    const half3 tapInnerTopLeft = sharedOddTaps[localRow][localColumn];
    const half3 tapInnerTopRight = sharedOddTaps[localRow][localColumn + 1u];

    const half3 tapMiddleLeft = sharedEvenTaps[localRow + 1u][localColumn];
    const half3 tapCenter = sharedEvenTaps[localRow + 1u][localColumn + 1u];
    const half3 tapMiddleRight = sharedEvenTaps[localRow + 1u][localColumn + 2u];

    const half3 tapInnerBottomLeft = sharedOddTaps[localRow + 1u][localColumn];
    const half3 tapInnerBottomRight = sharedOddTaps[localRow + 1u][localColumn + 1u];

    const half3 tapBottomLeft = sharedEvenTaps[localRow + 2u][localColumn];
    const half3 tapBottomCenter = sharedEvenTaps[localRow + 2u][localColumn + 1u];
    const half3 tapBottomRight = sharedEvenTaps[localRow + 2u][localColumn + 2u];

    // Pre-multiply taps by normalized weights before summing so fp16 intermediates never exceed 64000 (zero Inf/NaN).
    half3 resultHalf;
    if (prefilter) {
        const half quarterWeight = half(0.25h);
        const half3 groupCenter = tapInnerTopLeft * quarterWeight + tapInnerTopRight * quarterWeight +
                                  tapInnerBottomLeft * quarterWeight + tapInnerBottomRight * quarterWeight;
        const half3 groupTopLeft = tapTopLeft * quarterWeight + tapTopCenter * quarterWeight +
                                   tapMiddleLeft * quarterWeight + tapCenter * quarterWeight;
        const half3 groupTopRight = tapTopCenter * quarterWeight + tapTopRight * quarterWeight +
                                    tapCenter * quarterWeight + tapMiddleRight * quarterWeight;
        const half3 groupBottomLeft = tapMiddleLeft * quarterWeight + tapCenter * quarterWeight +
                                      tapBottomLeft * quarterWeight + tapBottomCenter * quarterWeight;
        const half3 groupBottomRight = tapCenter * quarterWeight + tapMiddleRight * quarterWeight +
                                       tapBottomCenter * quarterWeight + tapBottomRight * quarterWeight;

        const float weightCenter = 0.5 * evaluateBloomKarisWeightFromHalf(groupCenter);
        const float weightTopLeft = 0.125 * evaluateBloomKarisWeightFromHalf(groupTopLeft);
        const float weightTopRight = 0.125 * evaluateBloomKarisWeightFromHalf(groupTopRight);
        const float weightBottomLeft = 0.125 * evaluateBloomKarisWeightFromHalf(groupBottomLeft);
        const float weightBottomRight = 0.125 * evaluateBloomKarisWeightFromHalf(groupBottomRight);
        const float inverseTotalWeight =
            1.0 / max(weightCenter + weightTopLeft + weightTopRight + weightBottomLeft + weightBottomRight, 1.0e-5);
        resultHalf = groupCenter * half(weightCenter * inverseTotalWeight) +
                     groupTopLeft * half(weightTopLeft * inverseTotalWeight) +
                     groupTopRight * half(weightTopRight * inverseTotalWeight) +
                     groupBottomLeft * half(weightBottomLeft * inverseTotalWeight) +
                     groupBottomRight * half(weightBottomRight * inverseTotalWeight);
    } else {
        const half weightCenterAndInner = half(0.125h);
        const half weightCardinal = half(0.0625h);
        const half weightCorner = half(0.03125h);
        resultHalf = tapCenter * weightCenterAndInner +
                     (tapTopLeft * weightCorner + tapTopRight * weightCorner +
                      tapBottomLeft * weightCorner + tapBottomRight * weightCorner) +
                     (tapTopCenter * weightCardinal + tapMiddleLeft * weightCardinal +
                      tapMiddleRight * weightCardinal + tapBottomCenter * weightCardinal) +
                     (tapInnerTopLeft * weightCenterAndInner + tapInnerTopRight * weightCenterAndInner +
                      tapInnerBottomLeft * weightCenterAndInner + tapInnerBottomRight * weightCenterAndInner);
    }

    destinationTexture.Store(
        threadIdentifier.xy,
        half4(sanitizeHalfRadiance3(resultHalf, half(filmicMaximumBloomMipRadiance)), half(1.0h)));
}
