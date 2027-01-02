// #730 Underwater Spectral Extinction Pass (runs strictly when camera is submerged below fluid surface):
// Applies exact per-channel RGB Beer-Lambert view-path attenuation exp(-a_eff * viewDistance) via multiplicative
// hardware blend (ZERO * SRC + SRC_COLOR * DST), requiring zero intermediate color copy on HDR or SDR targets.
// References: Pope & Fry (1997); Mobley (1994) (docs/credits.md).
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "unified-fluid/UnifiedFluidWaveNormalHelpers.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space3);
ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms : register(b1, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t0, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 3)]] ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms;
[[vk::binding(0, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

uint loadExtinctionVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float submersionDepthMeters = opticsUniforms.underwaterMediumParameters.y;
    if (submersionDepthMeters <= 1.0e-4) {
        return half4(1.0h, 1.0h, 1.0h, 1.0h);
    }

    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const uint targetWidthPixels = opticsUniforms.targetAndViewportDimensions.x;
    const uint targetHeightPixels = opticsUniforms.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidthPixels || pixelCoordinate.y >= targetHeightPixels) {
        return half4(1.0h, 1.0h, 1.0h, 1.0h);
    }

    const uint depthBits = loadExtinctionVisibilityDepthBits(pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x);
    float3 viewRayUnit = float3(0.0, 0.0, 1.0);
    float underwaterViewPathMeters = 0.0;
    reconstructSubmergedViewRayAndPathMeters(pixelCoordinate, cameraFrame, opticsUniforms, depthBits, 64.0, 96.0,
                                             viewRayUnit, underwaterViewPathMeters);

    const float turbidityFraction = saturate(opticsUniforms.underwaterMediumParameters.z);
    const float3 baseAbsorptionPerMeter =
        max(opticsUniforms.underwaterAbsorptionAndBackscatter.xyz, float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 effectiveExtinctionPerMeter =
        baseAbsorptionPerMeter * (1.0 + 1.65 * turbidityFraction) + float3(0.06, 0.055, 0.045) * turbidityFraction;
    const float3 spectralTransmittanceRgb = exp(-effectiveExtinctionPerMeter * max(underwaterViewPathMeters, 0.0));
    return half4(half3(saturate(spectralTransmittanceRgb)), half(1.0h));
}
