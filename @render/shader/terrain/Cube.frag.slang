import Common;
import Atmosphere;
import CubeFace;

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;   // far range of cascades 0..3 (m)
    float4 shadowParams;    // x = texelSize0, y = bias, z = active [0/1], w = snowCover [0..1]
    float4 cloudPlace0;     // xy = near cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudPlace1;     // xy = far cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudBeyond;     // x = fallback cloud transmittance beyond far map
};

struct PaletteUniforms {
    float4 colors[64]; // rgb = linear material albedo, a = loose grain flag [0/1]
};

[[vk::binding(0, 3)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b2, space3);
[[vk::binding(3, 3)]] ConstantBuffer<PaletteUniforms> uPalette : register(b3, space3);

[[vk::binding(0, 2)]] Sampler2D shadowMap0 : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D shadowMap1 : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D shadowMap2 : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D shadowMap3 : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D cloudShadow0 : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D cloudShadow1 : register(t5, space2) : register(s5, space2);

struct FSIn {
    float3 worldPos  : TEXCOORD0;
    float3 normal    : TEXCOORD1;
    float2 across    : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
};

float sampleCascade(Sampler2D smap, float4 lightClip, float texelSize) {
    float3 ndc = lightClip.xyz / max(abs(lightClip.w), 1e-6);
    float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.002 || uv.x > 0.998 || uv.y < 0.002 || uv.y > 0.998 || ndc.z <= 0.0 || ndc.z >= 1.0) {
        return 1.0;
    }
    // 4-tap rotated Poisson PCF for clean crisp voxel shadows.
    static const float2 offsets[4] = {
        float2(-0.75, -0.35), float2(0.35, -0.75),
        float2( 0.75,  0.35), float2(-0.35, 0.75)
    };
    float lit = 0.0;
    for (int i = 0; i < 4; ++i) {
        float d = smap.SampleLevel(uv + offsets[i] * texelSize, 0.0).r;
        // Standard ortho depth [0..1] where smaller z = closer to sun.
        lit += (ndc.z <= d + uShadow.shadowParams.y) ? 1.0 : 0.0;
    }
    return lit * 0.25;
}

float evalSunShadow(float3 worldPos, float3 normal, float range) {
    if (uShadow.shadowParams.z < 0.5) return 1.0;
    float3 p = worldPos + normal * clamp(0.04 + range * 0.0012, 0.04, 1.5);
    // Match curved shadow caster coordinates (DREV-045).
    float drop = horizonDropFrom(p.xz, uCube.eyeAndRadius.xz, uCube.eyeAndRadius.w);
    float4 p4 = float4(p.x, p.y - drop, p.z, 1.0);
    if (range < uShadow.cascadeSplits.x) {
        return sampleCascade(shadowMap0, mul(uShadow.lightViewProj[0], p4), uShadow.shadowParams.x);
    } else if (range < uShadow.cascadeSplits.y) {
        return sampleCascade(shadowMap1, mul(uShadow.lightViewProj[1], p4), uShadow.shadowParams.x * 1.5);
    } else if (range < uShadow.cascadeSplits.z) {
        return sampleCascade(shadowMap2, mul(uShadow.lightViewProj[2], p4), uShadow.shadowParams.x * 1.5);
    } else if (range < uShadow.cascadeSplits.w) {
        return sampleCascade(shadowMap3, mul(uShadow.lightViewProj[3], p4), uShadow.shadowParams.x * 1.5);
    }
    return 1.0;
}

float sampleCloudShadow4(Sampler2D cmap, float2 at) {
    static const float kTap = 0.75 / 512.0;
    return (cmap.SampleLevel(at + float2( kTap,  kTap), 0.0).r
          + cmap.SampleLevel(at + float2(-kTap,  kTap), 0.0).r
          + cmap.SampleLevel(at + float2( kTap, -kTap), 0.0).r
          + cmap.SampleLevel(at + float2(-kTap, -kTap), 0.0).r) * 0.25;
}

// 1:1 port of @game/src/clouds/fn/cloudShadow.ts: projects ground point along sun rays onto near/far cloud shadow maps.
float evalCloudShadow(float3 worldPos) {
    float3 sun = uSky.sunDirAndEclipse.xyz;
    if (sun.y <= 0.0 || uShadow.cloudPlace1.z <= 0.0) return 1.0;
    float invY = max(sun.y, 0.12);

    float4 p0 = uShadow.cloudPlace0;
    float2 foot0 = worldPos.xz - sun.xz * ((worldPos.y - p0.w) / invY);
    float2 at0 = (foot0 - p0.xy) / max(p0.z, 1.0) + 0.5;
    float2 edge0 = min(at0, 1.0 - at0);
    float nearHeld = smoothstep(0.0, 0.06, min(edge0.x, edge0.y)) * ((p0.z > 0.0) ? 1.0 : 0.0);

    float nearLit = (nearHeld > 0.001) ? sampleCloudShadow4(cloudShadow0, at0) : 1.0;
    float farMix = uShadow.cloudBeyond.x;
    if (nearHeld < 0.999) {
        float4 p1 = uShadow.cloudPlace1;
        float2 foot1 = worldPos.xz - sun.xz * ((worldPos.y - p1.w) / invY);
        float2 at1 = (foot1 - p1.xy) / max(p1.z, 1.0) + 0.5;
        float2 edge1 = min(at1, 1.0 - at1);
        float farHeld = smoothstep(0.0, 0.06, min(edge1.x, edge1.y)) * ((p1.z > 0.0) ? 1.0 : 0.0);
        if (farHeld > 0.001) {
            farMix = lerp(uShadow.cloudBeyond.x, sampleCloudShadow4(cloudShadow1, at1), farHeld);
        }
    }
    return lerp(farMix, nearLit, nearHeld);
}

// Broad multi-octave world-anchored terrain variation matching groundTone.ts.
float3 evalGroundTone(float3 baseColor, float3 p, float loose) {
    float s1 = groundHash(floor(p * 0.125)) - 0.5;
    float s2 = groundHash(floor(p * 0.025)) - 0.5;
    float s3 = groundHash(floor(p * 0.004)) - 0.5;
    float v = s1 * 0.07 + s2 * 0.10 + s3 * 0.09;
    float gain = lerp(1.0, 1.25, loose);
    return max(baseColor * (1.0 + v * gain), float3(0.01));
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    uint lvl = min(faceLevel(i.faceZW), MAX_CUBE_LEVELS - 1u);
    LevelRow row = uCube.levels[lvl];
    float edge = row.ownMinAndEdge.w;
    float yEdge = row.innerMaxAndYEdge.w;
    float3 edgeVec = float3(edge, yEdge, edge);

    float3 normal = normalize(i.normal);
    float3 inside = i.worldPos - normal * (edgeVec * 0.01);

    // Exact fragment-level LOD transition clipping (eliminates overlap z-fighting between adjacent LOD rings).
    if (uCube.scaleAndClip.z > 0.5) {
        bool outOwn = any(inside < (row.ownMinAndEdge.xyz - row.ownMaxAndPad.w)) ||
                      any(inside > (row.ownMaxAndPad.xyz + row.ownMaxAndPad.w));
        bool inInner = all(inside >= row.innerMinAndZero.xyz) && all(inside <= row.innerMaxAndYEdge.xyz);
        if (outOwn || inInner) discard;
    }

    float3 fromEye = i.worldPos - uCube.eyeAndRadius.xyz;
    float range = length(fromEye);

    uint matId = min(faceMaterial(i.faceZW), 63u);
    float4 pal = uPalette.colors[matId];
    float loose = pal.a;

    // World-anchored cube lattice seams & sub-voxel specks (fade smoothly before sub-pixel aliasing).
    float repeat = min(2048.0, 4096.0 / max(edge, 0.125));
    float3 repSpan = repeat * edgeVec;
    float3 nearAnchor = uCube.grainAnchor.xyz - repSpan * floor(uCube.grainAnchor.xyz / repSpan);
    float3 cell = (inside + nearAnchor) / edgeVec;
    float pixel = max(max(fwidth(cell.x), fwidth(cell.y)), fwidth(cell.z));
    float3 cube = floor(cell);
    float3 wrappedCube = cube - repeat * floor(cube / repeat);
    float own = groundHash(wrappedCube);

    float tone = 1.0;
    if (pixel < 0.57) {
        float3 f = frac(cell);
        float3 within = min(f, 1.0 - f) + abs(normal);
        float seam = smoothstep(0.015, 0.09, min(min(within.x, within.y), within.z));
        tone += (1.0 - smoothstep(0.14, 0.57, pixel)) * ((own - 0.5) * lerp(0.08, 0.14, loose) - (1.0 - seam) * 0.04);
    }
    if (pixel < 0.12) {
        float3 c4 = floor(cell * 4.0);
        float coarse = groundHash(c4 - repeat * 4.0 * floor(c4 / (repeat * 4.0)));
        float3 c12 = floor(cell * 12.0) + 7.0;
        float fines = groundHash(c12 - repeat * 12.0 * floor(c12 / (repeat * 12.0)));
        float specks = (coarse - 0.5) * 0.6 + step(0.94, coarse) * 0.5 - step(coarse, 0.07) * 0.5;
        tone += (specks * (1.0 - smoothstep(0.04, 0.12, pixel))
               + (fines - 0.5) * (1.0 - smoothstep(0.015, 0.04, pixel))) * lerp(0.07, 0.20, loose);
    }

    float3 bare = evalGroundTone(pal.rgb, (cube + 0.5) * edgeVec + (uCube.grainAnchor.xyz - nearAnchor), loose) * tone;

    // Optional local snow dusting on upward faces when snowpack is present.
    float snowShare = clamp(uShadow.shadowParams.w, 0.0, 1.0) * smoothstep(0.4, 0.9, normal.y);
    float3 snowCol = float3(0.84, 0.88, 0.93) * (tone * 0.25 + 0.75);
    float3 ground = lerp(bare, snowCol, snowShare);
    float3 albedo = lerp(ground, float3(0.6), uSky.sunDiscAndPlain.w);

    // 2-bit per-corner ambient occlusion blended across the greedy quad.
    uint occ = faceOcclusion(i.faceZW);
    float c0 = float((occ >> 0u) & 3u);
    float c1 = float((occ >> 2u) & 3u);
    float c2 = float((occ >> 4u) & 3u);
    float c3 = float((occ >> 6u) & 3u);
    float2 ac = saturate(i.across);
    float occVal = lerp(lerp(c0, c1, ac.x), lerp(c2, c3, ac.x), ac.y);
    float open = pow(0.82, occVal);

    float ndl = dot(normal, uSky.sunDirAndEclipse.xyz);
    float lit = (ndl > 0.0) ? (evalSunShadow(i.worldPos, normal, range) * evalCloudShadow(i.worldPos)) : 0.0;

    float3 light = evalFaceLight(uSky, normal, open, lit)
                 + evalFlashlight(uSky, i.worldPos, normal) * (1.0 - uSky.sunDiscAndPlain.w);

    bool isMagma = (uCube.grainAnchor.w >= 0.0) && (matId == uint(uCube.grainAnchor.w));
    float heat = clamp(own * 0.75 + 0.25, 0.25, 1.0);
    float3 magmaGlow = lerp(float3(1.15, 0.16, 0.02), float3(3.2, 1.05, 0.16), heat);
    float3 radiance = isMagma ? magmaGlow : (albedo * light * INV_PI);

    return float4(airFade(uSky, radiance, fromEye / max(range, 1e-4), range), 1.0);
}
