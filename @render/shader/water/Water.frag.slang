import Common;
import Atmosphere;
import CubeFace;

[[vk::binding(0, 3)]] ConstantBuffer<CubeUniforms> uCube;
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky;

struct FSIn {
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    nointerpolation uint2 faceZW : TEXCOORD2;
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

    // Gentle multi-frequency capillary wave perturbation for lively natural reflections.
    float t = uSky.skySideAndTime.w;
    float2 p = i.worldPos.xz + uCube.grainAnchor.xz;
    float w1 = sin(p.x * 0.65 + p.y * 0.35 + t * 1.65) * 0.025;
    float w2 = cos(p.x * 0.38 - p.y * 0.82 + t * 1.25) * 0.022;
    float w3 = sin(p.x * 1.75 + p.y * 1.45 - t * 2.40) * 0.010;
    float rippleAtten = 1.0 - smoothstep(120.0, 1400.0, range);
    float3 N = normalize(i.normal + float3(w1 + w3, 0.0, w2 - w3) * rippleAtten);

    float ndv = saturate(dot(N, V));
    float fresnel = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);

    float3 R = reflect(-V, N);
    R.y = max(R.y, 0.01);
    float3 skyRefl = evalSkyRadiance(uSky, normalize(R));

    // Deep ocean/lake absorption tint illuminated by sky hemisphere & Sun.
    float3 deepScatter = float3(0.018, 0.068, 0.115) * (uSky.skyAmbientAndSea.rgb * 0.65 + uSky.sunLightAndExp.rgb * max(uSky.sunDirAndEclipse.y, 0.0) * 0.35);

    // Crisp GGX-like solar & lunar specular glint on wavelets.
    float3 H = normalize(V + uSky.sunDirAndEclipse.xyz);
    float ndh = saturate(dot(N, H));
    float specSun = pow(ndh, 320.0) * 1.8 + pow(ndh, 36.0) * 0.08;
    float3 sunGlint = uSky.sunLightAndExp.rgb * (specSun * smoothstep(-0.02, 0.08, uSky.sunDirAndEclipse.y));

    float3 Hm = normalize(V + uSky.moonDirAndIllum.xyz);
    float specMoon = pow(saturate(dot(N, Hm)), 180.0) * 0.14 * uSky.moonDirAndIllum.w * smoothstep(0.0, 0.15, uSky.moonDirAndIllum.y);
    float3 moonGlint = float3(0.55, 0.68, 0.88) * specMoon;

    float3 col = lerp(deepScatter, skyRefl, fresnel) + sunGlint + moonGlint;
    col = airFade(uSky, col, -V, range);

    float alpha = clamp(0.76 + fresnel * 0.23, 0.76, 0.99);
    return float4(col, alpha);
}
