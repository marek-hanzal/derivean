// 1:1 Slang port of SpaceBackdropWgsl: 8K NASA/GSFC Gaia Milky Way + orbital atmospheric/volcanic limb halo.
import Common;

struct GlobeUniforms {
    float4x4 viewProj;
    float4 eye;          // xyz = camera ECEF, w = aspect
    float4 sun;          // xyz = sun ECEF unit dir, w = seaLevel
    float4 right;        // xyz = camera right, w = tanHalfFov
    float4 up;           // xyz = camera up, w = isHadean (1 if oceanless magma world)
    float4 forward;      // xyz = camera forward, w = planetRadius
    float4 j2000X;       // xyz = J2000 +X in ECEF, w = viewportWidthPx
    float4 j2000Y;       // xyz = J2000 +Y in ECEF, w = viewportHeightPx
    float4 j2000Z;       // xyz = J2000 +Z in ECEF, w = showTectonicPlates (0/1)
    float4 auroraDipole; // xyz = magnetic north dipole ECEF, w = ovalLatRad
    float4 auroraParams; // x = ovalWidthRad, y = intensity, z = oxygenShare, w = timeSec
    float4 inspectParams;// x = lens (0..6), y = showGrid (0/1), z = flatLit (0/1), w = hasWeather (0/1)
    float4 playerEcef;   // xyz = player unit ECEF, w = showPlayer (0/1)
};

[[vk::binding(0, 3)]] ConstantBuffer<GlobeUniforms> u : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D mwTex : register(t0, space2) : register(s0, space2);

struct FSIn {
    float2 ndc : TEXCOORD0;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float sx = input.ndc.x * u.eye.w * u.right.w;
    float sy = input.ndc.y * u.right.w;
    float3 ray = normalize(u.forward.xyz + u.right.xyz * sx + u.up.xyz * sy);

    float proj = max(0.0, -dot(u.eye.xyz, ray));
    float closest = length(u.eye.xyz + ray * proj);
    float rim = max(0.0, closest - 1.0);
    float halo = exp(-rim * 22.0) * 0.55 + exp(-rim * 6.5) * 0.14;

    // Rotate ECEF ray -> J2000 equatorial -> Galactic (IAU 1958 / Hipparcos) and sample 8K NASA Gaia Milky Way.
    float3 j = float3(dot(ray, u.j2000X.xyz), dot(ray, u.j2000Y.xyz), dot(ray, u.j2000Z.xyz));
    float gx = dot(j, float3(-0.0548755604, -0.8734370902, -0.4838350155));
    float gy = dot(j, float3( 0.4941094279, -0.4448296300,  0.7469822445));
    float gz = dot(j, float3(-0.8676661490, -0.1980763734,  0.4559837762));
    float glon = atan2(gy, gx);
    float mwU = frac(0.5 - glon / TWO_PI);
    float mwV = 0.5 - asin(clamp(gz, -1.0, 1.0)) / PI;
    float3 mwLin = max(mwTex.SampleLevel(float2(mwU, mwV), 0.0).rgb, float3(0.0)) * 0.36;

    float sunSide = smoothstep(-0.25, 0.55, dot(ray, u.sun.xyz));
    float3 glowColor = lerp(float3(0.06, 0.24, 0.88), float3(0.90, 0.14, 0.02), u.up.w);
    float3 bgLin = float3(0.0006, 0.0011, 0.0022) + mwLin + glowColor * halo * (0.08 + 0.92 * sunSide);
    return float4(pow(max(bgLin, float3(0.0)), float3(1.0 / 2.2)), 1.0);
}
