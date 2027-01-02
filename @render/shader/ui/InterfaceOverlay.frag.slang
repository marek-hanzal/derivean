#include "filmic-post-process/HighDynamicRangeDisplayOutput.slang"

// RmlUi premultiplied-alpha HUD overlay compositing onto SDR, Apple EDR (RGBA16F), or HDR10 (R10G10B10A2 Rec.2020 PQ)
// swapchains at comfortable SDR paper-white luminance so UI text and panels stay crisp without over-brightening.
struct InterfaceFragmentUniforms {
    // x: sampleTexture (> 0.5), y: displayOutputMode (0 = SDR, 1 = Apple EDR, 2 = HDR10 PQ),
    // z: sdrPaperWhiteNits ([80, 500]), w: edrPaperWhiteScale (1.0 on Apple EDR).
    float4 flags;
};

[[vk::binding(0, 3)]] ConstantBuffer<InterfaceFragmentUniforms> interfaceFragmentUniforms : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D interfaceTexture : register(t0, space2) : register(s0, space2);

struct InterfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float4 vertexColor : TEXCOORD0;
    float2 textureCoordinate : TEXCOORD1;
};

[shader("fragment")]
float4 fragmentMain(InterfaceVertexOutput input) : SV_Target {
    // Hoist texture sampling unconditionally outside the dynamic sentinel-UV branch so quad derivatives stay well-defined
    // across coalesced textured/untextured RmlUi draws (fallbackWhiteTexture_ is always bound when untextured).
    const bool sampleTexture = (interfaceFragmentUniforms.flags.x > 0.5) && (input.textureCoordinate.x > -1.0e4);
    const float2 safeTextureCoordinate = sampleTexture ? input.textureCoordinate : float2(0.0, 0.0);
    const float4 rawSampledTexel = interfaceTexture.Sample(safeTextureCoordinate);
    const float4 sampledTexel = sampleTexture ? rawSampledTexel : float4(1.0, 1.0, 1.0, 1.0);
    const float4 premultipliedSrgb = input.vertexColor * sampledTexel;
    const uint outputMode = uint(max(interfaceFragmentUniforms.flags.y, 0.0) + 0.5);
    if (outputMode == displayOutputModeStandardDynamicRange) {
        return premultipliedSrgb;
    }

    const float alpha = saturate(premultipliedSrgb.a);
    if (alpha <= 1.0e-5) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }
    const float3 straightSrgb = saturate(premultipliedSrgb.rgb / alpha);
    const float3 straightLinearRec709 = decodeSrgbToLinear(straightSrgb);
    if (outputMode == displayOutputModeAppleExtendedDynamicRange) {
        const float paperWhiteScale = max(interfaceFragmentUniforms.flags.w, 0.25);
        return float4(straightLinearRec709 * (paperWhiteScale * alpha), alpha);
    }

    const float paperWhiteNits = clamp(interfaceFragmentUniforms.flags.z, 80.0, 500.0);
    const float3 straightLinearRec2020 = max(mul(rec709ToRec2020Matrix, straightLinearRec709), float3(0.0, 0.0, 0.0));
    const float3 encodedPq = encodeNitsToPqSt2084(straightLinearRec2020 * paperWhiteNits);
    return float4(encodedPq * alpha, alpha);
}
