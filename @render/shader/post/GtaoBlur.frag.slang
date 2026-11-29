// 1:1 Slang port of gtaoBlurNode: edge-stopping 3x3 cross-bilateral filter on shared half-res linear depth.
struct GtaoBlurUniforms {
    float4 params; // xy = halfSize, z = farPlane (1e6), w = unused
};

[[vk::binding(0, 3)]] ConstantBuffer<GtaoBlurUniforms> uBlur : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D rawAoTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D halfDepthTex : register(t1, space2) : register(s1, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float2 halfSize = max(uBlur.params.xy, float2(1.0));
    float2 texel = 1.0 / halfSize;
    float skyGate = uBlur.params.z * 0.99;

    float zLin = halfDepthTex.SampleLevel(input.uv, 0.0).r;
    if (zLin >= skyGate || zLin > 850.0) return float4(0.0, 0.0, 0.0, 1.0);
    float zC = log2(max(zLin, 0.01));

    float4 sum = rawAoTex.SampleLevel(input.uv, 0.0);
    float wSum = 1.0;
    for (int oy = -1; oy <= 1; ++oy) {
        for (int ox = -1; ox <= 1; ++ox) {
            if (ox == 0 && oy == 0) continue;
            float2 uvS = saturate(input.uv + float2(float(ox), float(oy)) * texel);
            float zSLin = halfDepthTex.SampleLevel(uvS, 0.0).r;
            float zS = (zSLin < skyGate) ? log2(max(zSLin, 0.01)) : (zC + 10.0);
            float dz = abs(zS - zC);
            float spatial = (ox == 0 || oy == 0) ? 0.78 : 0.55;
            float w = spatial * exp(-dz * dz * 140.0);
            sum += rawAoTex.SampleLevel(uvS, 0.0) * w;
            wSum += w;
        }
    }
    return sum / max(wSum, 1e-5);
}
