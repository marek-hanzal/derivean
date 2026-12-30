#include "hdr-bloom/HdrBloomCommon.slang"
#include "temporal-antialiasing/TemporalSharpeningCommon.slang"
#include "world/CameraDisplayTransform.slang"

[[vk::binding(0, 3)]] ConstantBuffer<HdrBloomCompositeUniforms> uniforms : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sceneHdrTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D bloomMipTexture : register(t1, space2) : register(s1, space2);

// Composites optional post-TAA Robust Contrast-Adaptive Sharpening (AMD FidelityFX RCAS, strictly outside the
// temporal history feedback loop) and subtle physical optical veiling glare onto linear HDR scene radiance strictly
// before 16.5 EV AgX tone mapping and sub-bit Interleaved Gradient Noise sRGB encoding.
[shader("fragment")]
float4 fragmentMain(HdrBloomVertexOutput input) : SV_Target {
    const float2 coordinate = input.textureCoordinate;
    const float sharpeningStrength = uniforms.bloomParameters.z;
    const float3 sceneRadiance = sharpeningStrength > 1.0e-4
        ? applyContrastAdaptiveSharpeningLinearRadiance(
              sceneHdrTexture, coordinate, uniforms.inverseSceneDimensionsAndReserved.xy,
              uniforms.activeViewportCoordinateBounds, sharpeningStrength)
        : sanitizeHdrBloomRadiance(sceneHdrTexture.SampleLevel(coordinate, 0.0).rgb,
                                   hdrBloomMaximumSafeFloat10Radiance);
    const float3 bloomRadiance = sanitizeHdrBloomRadiance(bloomMipTexture.SampleLevel(coordinate, 0.0).rgb,
                                                          hdrBloomMaximumSafeFloat10Radiance);
    const float bloomIntensity = uniforms.bloomParameters.x;
    const float exposureScale = uniforms.bloomParameters.y > 0.0 ? uniforms.bloomParameters.y : 1.0;
    const float3 combinedLinearRadiance = sceneRadiance + bloomRadiance * bloomIntensity;
    const float3 displayLinear = applyAgxToneMapping(combinedLinearRadiance, exposureScale);
    return float4(encodeLinearToDitheredSrgb(displayLinear, input.clipPosition.xy), 1.0);
}
