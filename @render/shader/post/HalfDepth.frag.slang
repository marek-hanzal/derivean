// Extracts half-res linear view-space depth (R32F, m; 1e6 for sky) shared by clouds, fog, and GTAO/SSGI (DREV-042).
struct HalfDepthUniforms {
    float4 params; // xy = fullSize px, z = nearPlane m, w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<HalfDepthUniforms> uHalf : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sceneDepthTex : register(t0, space2) : register(s0, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

[shader("fragment")]
float fsMain(FSIn input) : SV_Target0 {
    float2 halfSize = max(floor(uHalf.params.xy * 0.5), float2(1.0));
    float2 hPix = floor(input.uv * halfSize);
    // Align half-res texel h strictly to full-res pixel center 2*h + 0.5 (matches Resolve & bilateral upsample).
    float2 fullUv = clamp((hPix * 2.0 + 0.5) / max(uHalf.params.xy, float2(1.0)), float2(0.0001), float2(0.9999));
    float raw = sceneDepthTex.SampleLevel(fullUv, 0.0).r;
    return (raw > 1e-9) ? (uHalf.params.z / raw) : 1e6;
}
