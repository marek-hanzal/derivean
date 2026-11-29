import Common;
import Atmosphere;
import CubeFace;

struct WaveCompGpu {
    float4 dirAmpLen;
    float4 spdSteepPh;
};

struct WaveUniforms {
    float4 meta;       // x = time s, y = tideHeight m, z = windSpeed m/s, w = significantHeight m
    float4 absorption; // rgb = Beer-Lambert k(R,G,B), w = rainIntensity
    float4 scatter;    // rgb = backscatter albedo, w = unused
    WaveCompGpu comps[6];
};

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;
    float4 shadowParams;
    float4 cloudPlace0;
    float4 cloudPlace1;
    float4 cloudBeyond;
};

[[vk::binding(0, 3)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<WaveUniforms> uWave : register(b2, space3);
[[vk::binding(3, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b3, space3);
[[vk::binding(0, 2)]] Sampler2D cloudShadow0 : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D cloudShadow1 : register(t1, space2) : register(s1, space2);

float evalWaterCloudShadow(float3 worldPos) {
    float3 sun = uSky.sunDirAndEclipse.xyz;
    if (sun.y <= 0.0 || uShadow.cloudPlace1.z <= 0.0) return 1.0;
    float invY = max(sun.y, 0.12);
    float4 p0 = uShadow.cloudPlace0;
    float2 foot0 = worldPos.xz - sun.xz * ((worldPos.y - p0.w) / invY);
    float2 at0 = (foot0 - p0.xy) / max(p0.z, 1.0) + 0.5;
    float2 edge0 = min(at0, 1.0 - at0);
    float nearHeld = smoothstep(0.0, 0.06, min(edge0.x, edge0.y)) * ((p0.z > 0.0) ? 1.0 : 0.0);
    float nearLit = (nearHeld > 0.001) ? cloudShadow0.SampleLevel(at0, 0.0).r : 1.0;
    float farMix = uShadow.cloudBeyond.x;
    if (nearHeld < 0.999) {
        float4 p1 = uShadow.cloudPlace1;
        float2 foot1 = worldPos.xz - sun.xz * ((worldPos.y - p1.w) / invY);
        float2 at1 = (foot1 - p1.xy) / max(p1.z, 1.0) + 0.5;
        float2 edge1 = min(at1, 1.0 - at1);
        float farHeld = smoothstep(0.0, 0.06, min(edge1.x, edge1.y)) * ((p1.z > 0.0) ? 1.0 : 0.0);
        if (farHeld > 0.001) farMix = lerp(uShadow.cloudBeyond.x, cloudShadow1.SampleLevel(at1, 0.0).r, farHeld);
    }
    return lerp(farMix, nearLit, nearHeld);
}

struct FSIn {
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    float  foam     : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
};

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    uint lvl = min(faceLevel(i.faceZW), MAX_CUBE_LEVELS - 1u);
    LevelRow row = uCube.levels[lvl];
    float edge = row.ownMinAndEdge.w;
    float yEdge = row.innerMaxAndYEdge.w;
    float3 inside = i.worldPos - normalize(i.normal) * float3(edge, yEdge, edge) * 0.01;

    if (uCube.scaleAndClip.z > 0.5) {
        bool outOwn = any(inside < (row.ownMinAndEdge.xyz - row.ownMaxAndPad.w)) ||
                      any(inside > (row.ownMaxAndPad.xyz + row.ownMaxAndPad.w));
        bool inInner = all(inside >= row.innerMinAndZero.xyz) && all(inside <= row.innerMaxAndYEdge.xyz);
        if (outOwn || inInner) discard;
    }

    float3 fromEye = i.worldPos - uCube.eyeAndRadius.xyz;
    float range = max(length(fromEye), 1e-4);
    float3 V = -fromEye / range;

    // Multi-frequency capillary ripples + wind-driven chop layered on top of analytic Gerstner wave normals.
    float t = uWave.meta.x;
    float windBoost = 0.6 + min(uWave.meta.z, 22.0) * 0.08;
    float2 p = i.worldPos.xz + uCube.grainAnchor.xz;
    float w1 = sin(p.x * 0.72 + p.y * 0.41 + t * 1.95) * 0.024 * windBoost;
    float w2 = cos(p.x * 0.43 - p.y * 0.89 + t * 1.48) * 0.021 * windBoost;
    float w3 = sin(p.x * 2.10 + p.y * 1.65 - t * 2.80) * 0.011 * windBoost;
    float rippleAtten = 1.0 - smoothstep(120.0, 1600.0, range);
    float3 N = normalize(i.normal + float3(w1 + w3, 0.0, w2 - w3) * rippleAtten);

    float ndv = saturate(dot(N, V));
    float fresnel = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);

    float3 R = reflect(-V, N);
    R.y = max(R.y, 0.01);
    float3 skyRefl = evalSkyRadiance(uSky, normalize(R));

    float cloudLit = evalWaterCloudShadow(i.worldPos);

    // Pope & Fry water chemistry backscatter & absorption tint illuminated by hemisphere + Sun.
    float3 waterTint = uWave.scatter.rgb * 4.5 + exp(-uWave.absorption.rgb * 8.0) * float3(0.014, 0.052, 0.088);
    float3 deepScatter = waterTint * (uSky.skyAmbientAndSea.rgb * 0.65 + uSky.sunLightAndExp.rgb * max(uSky.sunDirAndEclipse.y, 0.0) * (0.35 * cloudLit));

    // Crisp solar & lunar specular glint on wavelets.
    float3 H = normalize(V + uSky.sunDirAndEclipse.xyz);
    float ndh = saturate(dot(N, H));
    float specSun = pow(ndh, 320.0) * 1.9 + pow(ndh, 36.0) * 0.09;
    float3 sunGlint = uSky.sunLightAndExp.rgb * (specSun * cloudLit * smoothstep(-0.02, 0.08, uSky.sunDirAndEclipse.y));

    float3 Hm = normalize(V + uSky.moonDirAndIllum.xyz);
    float specMoon = pow(saturate(dot(N, Hm)), 180.0) * 0.16 * uSky.moonDirAndIllum.w * smoothstep(0.0, 0.15, uSky.moonDirAndIllum.y);
    float3 moonGlint = float3(0.55, 0.68, 0.88) * specMoon;

    // Whitecap crest foam in windy seas.
    float foamMask = saturate(i.foam * (0.4 + 0.6 * groundHash(floor(float3(p.x * 2.5, 0.0, p.y * 2.5)))));
    float3 foamCol = (uSky.skyAmbientAndSea.rgb + uSky.sunLightAndExp.rgb * max(uSky.sunDirAndEclipse.y, 0.0)) * 0.28;

    float3 col = lerp(deepScatter, skyRefl, fresnel) + sunGlint + moonGlint;
    col = lerp(col, foamCol, foamMask * 0.72);
    col = airFade(uSky, col, -V, range);

    float alpha = clamp(0.76 + fresnel * 0.23 + foamMask * 0.15, 0.76, 0.99);
    return float4(col, alpha);
}
