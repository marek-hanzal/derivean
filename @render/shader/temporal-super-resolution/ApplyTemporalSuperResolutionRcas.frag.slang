// Native-resolution HDR-safe AMD FidelityFX Robust Contrast-Adaptive Sharpening (RCAS) fragment pass.
// Reads the unsharpened native-resolution RGBA16F TSR history buffer and writes crisp finite linear HDR
// directly into the downstream HDR post-process scene target (zero history ringing feedback).
#include "temporal-super-resolution/TemporalSuperResolutionCommon.slang"
#include "world/OctahedralNormalEncoding.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> resolvedNativeHistoryTexture : register(t0, space2) : register(s0, space2);
ConstantBuffer<TemporalSharpeningUniforms> sharpeningUniforms : register(b0, space3);
#else
[[vk::binding(0, 2)]] Sampler2D<half4> resolvedNativeHistoryTexture;
[[vk::binding(0, 3)]] ConstantBuffer<TemporalSharpeningUniforms> sharpeningUniforms;
#endif

struct TemporalSuperResolutionFragmentInput {
    float4 clipPosition : SV_Position;
};

float3 sampleClampedNativeHistoryRgb(int2 pixelCoordinate, int2 minimumPixel, int2 maximumPixel,
                                     float2 inverseBackingSize) {
    const int2 clampedPixel = clamp(pixelCoordinate, minimumPixel, maximumPixel);
    const float2 sampleCoordinate = (float2(clampedPixel) + float2(0.5, 0.5)) * inverseBackingSize;
    const half3 rawHalf = resolvedNativeHistoryTexture.SampleLevel(sampleCoordinate, 0.0).rgb;
    return float3(sanitizeHalfRadiance3(rawHalf, half(temporalSuperResolutionMaximumLinearRadiance)));
}

[shader("fragment")]
half4 fragmentMain(TemporalSuperResolutionFragmentInput input) : SV_Target {
    const int2 minimumPixel = int2(sharpeningUniforms.displayViewportOriginAndExtent.xy);
    const int2 displayExtent = max(int2(sharpeningUniforms.displayViewportOriginAndExtent.zw), int2(1, 1));
    const int2 maximumPixel = minimumPixel + displayExtent - int2(1, 1);
    const int2 centerPixel = clamp(int2(floor(input.clipPosition.xy)), minimumPixel, maximumPixel);
    const float2 inverseBackingSize = sharpeningUniforms.sharpeningParameters.zw;

    const float3 centerLinearRgb =
        sampleClampedNativeHistoryRgb(centerPixel, minimumPixel, maximumPixel, inverseBackingSize);
    if (sharpeningUniforms.backingDimensionsAndFlags.z == 0u ||
        sharpeningUniforms.sharpeningParameters.x <= 1.0e-4) {
        return half4(clampLinearRadianceToSafeHalf3(centerLinearRgb, temporalSuperResolutionMaximumLinearRadiance),
                     half(1.0h));
    }

    const float3 northLinearRgb =
        sampleClampedNativeHistoryRgb(centerPixel + int2(0, -1), minimumPixel, maximumPixel, inverseBackingSize);
    const float3 southLinearRgb =
        sampleClampedNativeHistoryRgb(centerPixel + int2(0, 1), minimumPixel, maximumPixel, inverseBackingSize);
    const float3 westLinearRgb =
        sampleClampedNativeHistoryRgb(centerPixel + int2(-1, 0), minimumPixel, maximumPixel, inverseBackingSize);
    const float3 eastLinearRgb =
        sampleClampedNativeHistoryRgb(centerPixel + int2(1, 0), minimumPixel, maximumPixel, inverseBackingSize);

    const float3 sharpenedLinearRgb = evaluateRobustContrastAdaptiveSharpening(
        centerLinearRgb, northLinearRgb, southLinearRgb, westLinearRgb, eastLinearRgb,
        sharpeningUniforms.sharpeningParameters.x);
    const float maximumRadiance =
        min(max(sharpeningUniforms.sharpeningParameters.y, 1.0), temporalSuperResolutionMaximumLinearRadiance);
    const half3 boundedRadianceHalf = clampLinearRadianceToSafeHalf3(sharpenedLinearRgb, maximumRadiance);
    return half4(boundedRadianceHalf, half(1.0h));
}
