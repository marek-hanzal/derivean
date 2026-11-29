import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct VSOut {
    float4 pos   : SV_Position;
    float2 uv    : TEXCOORD0;
    float  glow  : TEXCOORD1;
    float  dist  : TEXCOORD2;
};

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target0 {
    if (uSky.sunDiscAndPlain.w > 0.5 || i.glow <= 0.001) discard;

    float v = i.uv.y * 2.0 - 1.0; // -1..1 across bolt width
    float v2 = v * v;
    // Blazing white-hot plasma channel surrounded by ionized nitrogen/oxygen violet-blue corona.
    float core = exp(-v2 * 16.0);
    float corona = exp(-v2 * 2.6) * 0.42;
    float endSoft = smoothstep(0.0, 0.04, i.uv.x) * smoothstep(1.0, 0.96, i.uv.x);
    float shape = (core + corona) * (0.85 + 0.15 * endSoft);

    float ext = max(uSky.airHaze.x, 1e-5) + 0.000045;
    float passAir = exp(-i.dist * ext * 0.65);

    float3 plasmaCol = lerp(float3(0.58, 0.74, 1.45), float3(1.0, 0.99, 1.0), saturate(core * 1.4));
    float3 col = plasmaCol * (shape * i.glow * passAir);
    return float4(col, saturate(shape));
}
