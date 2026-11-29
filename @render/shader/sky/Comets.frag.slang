import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct VSOut {
    float4 pos    : SV_Position;
    float4 style  : TEXCOORD0;
    float2 uv     : TEXCOORD1;
    float3 dir    : TEXCOORD2;
    float  isComa : TEXCOORD3;
};

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target {
    if (uSky.sunDiscAndPlain.w > 0.5) discard;

    float3 dir = normalize(i.dir);
    float r = max(uSky.skyGlowAndRadius.w, 1.0);
    float h = max(uSky.skyHorizonAndAlt.w, 0.0);
    float sinDip = (uSky.skyGlowAndRadius.w > 0.0) ? -sqrt(h * (2.0 * r + h)) / (r + h) : -0.02;
    float above = smoothstep(sinDip - 0.01, sinDip + 0.02, dir.y);
    if (above <= 0.001) discard;

    float skyB = uSky.skyAntiAndBright.w * uSky.skyZenithAndScale.w;
    float moonWash = pow(max(uSky.moonDirAndIllum.w, 0.0), 1.2)
                   * smoothstep(-0.02, 0.25, uSky.moonDirAndIllum.y)
                   * (1.0 - uSky.moonSunwardAndUmbra.w * 0.9);
    float darkSky = smoothstep(0.16, 0.006, skyB) * (1.0 - moonWash * 0.65);
    if (darkSky <= 0.004) discard;

    float shape = 0.0;
    if (i.isComa > 0.5) {
        float2 p = i.uv * 2.0 - 1.0;
        float r2 = dot(p, p);
        if (r2 > 1.0) discard;
        float edge = smoothstep(1.0, 0.72, r2);
        shape = (exp(-r2 * 5.0) * 0.55 + exp(-r2 * 26.0) * 1.35) * edge;
    } else {
        float along = lerp(-0.12, 1.0, i.uv.x);
        float v = i.uv.y * 2.0 - 1.0;
        float radial = exp(-v * v * 5.5) * smoothstep(1.0, 0.85, abs(v));
        float leadSoft = smoothstep(-0.12, 0.06, along);
        float tailFade = pow(saturate(1.0 - max(along, 0.0)), 1.8) * leadSoft;
        shape = radial * tailFade * 0.65;
    }

    float3 trans = skyTransmittance(uSky, dir);
    float3 col = i.style.rgb * (i.style.w * shape * darkSky * above) * trans;
    return float4(col, saturate(shape * darkSky * above));
}
