import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct FSIn {
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    float4 color    : TEXCOORD2;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    if (input.color.a < 0.0) {
        // Unlit glowing brush target outline.
        return float4(input.color.rgb, -input.color.a);
    }
    float3 N = normalize(input.normal);
    float3 lit = evalFaceLight(uSky, N, 1.0, 1.0) + evalFlashlight(uSky, input.worldPos, N);
    float3 col = input.color.rgb * lit * INV_PI;
    return float4(col, saturate(input.color.a));
}
