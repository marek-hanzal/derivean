import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct FSIn {
    float2 quad : TEXCOORD0;
    float  kind : TEXCOORD1;
    float  fade : TEXCOORD2;
};

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float r2 = dot(i.quad, i.quad);
    if (r2 > 1.0 || i.fade <= 0.005) discard;
    float shape = (i.kind > 0.5) ? exp(-r2 * 3.2) : (1.0 - abs(i.quad.x)) * (1.0 - i.quad.y * i.quad.y);
    float3 light = uSky.skyAmbientAndSea.rgb * 0.55 + uSky.sunLightAndExp.rgb * max(uSky.sunDirAndEclipse.y, 0.0) * 0.45 + float3(0.06);
    float3 col = (i.kind > 0.5) ? light * 0.85 : light * float3(0.72, 0.82, 0.94);
    float alpha = shape * i.fade * (i.kind > 0.5 ? 0.72 : 0.38);
    return float4(col, alpha);
}
