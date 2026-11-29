import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0;
    float2 quad  : TEXCOORD1;
    float3 dir   : TEXCOORD2;
};

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target {
    if (uSky.sunDiscAndPlain.w > 0.5) discard;
    float r2 = dot(i.quad, i.quad);
    if (r2 > 1.0) discard;

    float3 dir = normalize(i.dir);
    float r = max(uSky.skyGlowAndRadius.w, 1.0);
    float h = max(uSky.skyHorizonAndAlt.w, 0.0);
    float sinDip = (uSky.skyGlowAndRadius.w > 0.0) ? -sqrt(h * (2.0 * r + h)) / (r + h) : -0.02;
    if (dir.y < sinDip) discard;

    // Suppress faint stars in daylight / twilight / Full Moon veil.
    float moonWash = pow(max(uSky.moonDirAndIllum.w, 0.0), 1.2) * smoothstep(-0.02, 0.25, uSky.moonDirAndIllum.y) * (1.0 - uSky.moonSunwardAndUmbra.w * 0.9);
    float dayCut = smoothstep(0.16, 0.002, uSky.skyAntiAndBright.w * uSky.skyZenithAndScale.w);
    float vis = dayCut * (1.0 - moonWash * 0.65);
    if (vis < 0.005) discard;

    float3 trans = skyTransmittance(uSky, dir);
    float twinkle = (i.color.a < 0.0) ? 1.0 : (0.84 + 0.16 * sin(uSky.skySideAndTime.w * 5.2 + i.color.a * 62.83 + dir.x * 13.0));
    float airScint = lerp(1.0, twinkle, smoothstep(0.45, 0.02, dir.y) * uSky.skyZenithAndScale.w);
    float psf = exp(-r2 * 4.5);
    float3 col = i.color.rgb * trans * (psf * vis * airScint * 0.85);
    return float4(col, psf * vis);
}
