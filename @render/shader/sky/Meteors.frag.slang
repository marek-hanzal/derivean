import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0;
    float2 uv    : TEXCOORD1;
    float3 dir   : TEXCOORD2;
};

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target {
    if (uSky.sunDiscAndPlain.w > 0.5) discard;

    float3 dir = normalize(i.dir);
    float r = max(uSky.skyGlowAndRadius.w, 1.0);
    float h = max(uSky.skyHorizonAndAlt.w, 0.0);
    float sinDip = (uSky.skyGlowAndRadius.w > 0.0) ? -sqrt(h * (2.0 * r + h)) / (r + h) : -0.02;
    if (dir.y < sinDip) discard;

    float u = i.uv.x;             // 0 = trailing wake -> 1 = glowing head
    float v = i.uv.y * 2.0 - 1.0; // -1..1 across streak
    float leadFade = smoothstep(1.0, 0.95, u);
    float wake = pow(saturate(u), 2.1) * exp(-v * v * 8.5) * leadFade;
    float head = exp(-pow((u - 0.90) / 0.055, 2.0)) * exp(-v * v * 5.0) * i.color.a * leadFade;

    float3 trans = skyTransmittance(uSky, dir);
    float3 hotWhite = float3(1.0, 0.99, 0.96);
    float3 col = (i.color.rgb * wake + lerp(i.color.rgb, hotWhite, 0.65) * head) * trans;
    return float4(col, saturate(wake + head));
}
