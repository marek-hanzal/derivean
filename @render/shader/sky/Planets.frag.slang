import Common;
import Atmosphere;

[[vk::binding(0, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b0, space3);

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0; // rgb = linear color * flux, a = visual magnitude V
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

    // Magnitude-gated twilight visibility: Venus (V ~ -4.4) and Jupiter (-2.7) shine through evening/morning twilight,
    // while fainter outer planets fade cleanly with sky brightness and moonlight.
    float mag = i.color.a;
    float skyB = uSky.skyAntiAndBright.w * uSky.skyZenithAndScale.w;
    float brightLimit = 0.08 + max(0.0, 1.5 - mag) * 0.22;
    float twilightVis = smoothstep(brightLimit, brightLimit * 0.06, skyB);
    float moonWash = pow(max(uSky.moonDirAndIllum.w, 0.0), 1.2)
                   * smoothstep(-0.02, 0.25, uSky.moonDirAndIllum.y)
                   * (1.0 - uSky.moonSunwardAndUmbra.w * 0.9);
    float vis = twilightVis * (1.0 - moonWash * smoothstep(-1.5, 4.5, mag) * 0.60);
    if (vis < 0.005) discard;

    float3 trans = skyTransmittance(uSky, dir);
    // Crisp planetary PSF (steadier than stars) + faint optical diffraction cross on very bright Venus/Jupiter.
    float core = exp(-r2 * 7.0);
    float halo = exp(-r2 * 2.2) * 0.22;
    float crossBoost = smoothstep(-1.2, -3.8, mag);
    float spikes = (exp(-abs(i.quad.x) * 14.0) * exp(-abs(i.quad.y) * 3.0)
                  + exp(-abs(i.quad.y) * 14.0) * exp(-abs(i.quad.x) * 3.0)) * 0.20 * crossBoost;
    float shape = core + halo + spikes;

    float3 col = i.color.rgb * trans * (shape * vis * 0.92);
    return float4(col, saturate(shape * vis));
}
