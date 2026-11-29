// Cohesive voxel & far-cube terrain fragment shader (4-cascade PCF shadows, 2-cascade cloud shadows, 12-rung altitude snowline, wet pore moisture & mixtures, procedural grain, blackbody thermal lava, 479 lines).
import Common;
import Atmosphere;
import CubeFace;
import LavaLighting;
import Volcano;
import VolcanicLava;

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;   // far range of cascades 0..3 (m)
    float4 shadowParams;    // x = texelSize0, y = bias, z = active [0/1], w = fallback snowCover [0..1]
    float4 cloudPlace0;     // xy = near cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudPlace1;     // xy = far cloud shadow centreXZ, z = span m, w = plane Y
    float4 cloudBeyond;     // x = fallback cloud transmittance beyond far map
    float4 snowPlace;       // xy = fract offset on snow grid, zw = wrapped floor cell (cx0, cz0)
    float4 snowGrid;        // x = 1/cell, y = cells, z = active [0/1], w = seaLevel in render space
    float4 shoreGrid;       // xy = flow originXZ in render space, z = 1/span (1/m), w = active [0/1]
    float4 shoreWave;       // x = instantaneous seaWaterY in render space (m), y = Hs m, z = time s, w = windSpeed m/s
};

struct PaletteUniforms {
    float4 colors[64]; // rgb = linear material albedo, a = loose grain flag [0/1]
};

[[vk::binding(0, 3)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b2, space3);
[[vk::binding(3, 3)]] ConstantBuffer<PaletteUniforms> uPalette : register(b3, space3);

[[vk::binding(0, 2)]] Sampler2D shadowMap0        : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D shadowMap1        : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D shadowMap2        : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D shadowMap3        : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D cloudShadow0      : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D cloudShadow1      : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2DArray snowField    : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2DArray waterFlowTex : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray meltField    : register(t8, space2) : register(s8, space2);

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
    if (uShadow.shadowParams.z < 0.5 || uSky.sunDirAndEclipse.y <= -0.016) return 1.0;
    float3 p = worldPos + normal * clamp(0.04 + range * 0.0012, 0.04, 1.5);
    // Match curved shadow caster coordinates (DREV-045).
    float drop = horizonDropFrom(p.xz, uCube.eyeAndRadius.xz, uCube.eyeAndRadius.w);
    float4 p4 = float4(p.x, p.y - drop, p.z, 1.0);
    // Cascade texel scales match ShadowCascadeSizes {2048, 2048, 1024, 1024} with 12% overlap crossfade + smooth far fade.
    float t0 = uShadow.shadowParams.x;
    float t2 = uShadow.shadowParams.x * 2.0;
    float s0 = uShadow.cascadeSplits.x;
    float s1 = uShadow.cascadeSplits.y;
    float s2 = uShadow.cascadeSplits.z;
    float s3 = uShadow.cascadeSplits.w;
    if (range < s0) {
        float a = sampleCascade(shadowMap0, mul(uShadow.lightViewProj[0], p4), t0);
        float blend = smoothstep(s0 * 0.88, s0, range);
        if (blend > 0.001) {
            float b = sampleCascade(shadowMap1, mul(uShadow.lightViewProj[1], p4), t0);
            a = lerp(a, b, blend);
        }
        return a;
    } else if (range < s1) {
        float a = sampleCascade(shadowMap1, mul(uShadow.lightViewProj[1], p4), t0);
        float blend = smoothstep(s1 * 0.88, s1, range);
        if (blend > 0.001) {
            float b = sampleCascade(shadowMap2, mul(uShadow.lightViewProj[2], p4), t2);
            a = lerp(a, b, blend);
        }
        return a;
    } else if (range < s2) {
        float a = sampleCascade(shadowMap2, mul(uShadow.lightViewProj[2], p4), t2);
        float blend = smoothstep(s2 * 0.88, s2, range);
        if (blend > 0.001) {
            float b = sampleCascade(shadowMap3, mul(uShadow.lightViewProj[3], p4), t2);
            a = lerp(a, b, blend);
        }
        return a;
    } else if (range < s3) {
        float a = sampleCascade(shadowMap3, mul(uShadow.lightViewProj[3], p4), t2);
        return lerp(a, 1.0, smoothstep(s3 * 0.88, s3, range));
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
    if (sun.y <= -0.016 || uShadow.cloudPlace1.z <= 0.0) return uShadow.cloudBeyond.x;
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

// 1:1 port of @game/src/snow/fn/snowMass.ts against SnowLadder (12 rungs) + per-cell snowLine.
static const float kSnowHeights[12] = {
    0.0, 400.0, 800.0, 1200.0, 1600.0, 2000.0, 2500.0, 3000.0, 4000.0, 5000.0, 6500.0, 9000.0
};

float readSnowRung(float2 uv, int rung) {
    float4 v = snowField.SampleLevel(float3(uv, float(rung >> 2)), 0.0);
    int c = rung & 3;
    return (c == 0) ? v.x : ((c == 1) ? v.y : ((c == 2) ? v.z : v.w));
}

float evalSnowCell(int cx, int cz, float cellsF, float above, int upper, float low, float high) {
    int cellsI = max(int(cellsF), 1);
    int wx = clamp(cx, 0, cellsI - 1);
    int wz = clamp(cz, 0, cellsI - 1);
    float2 uv = (float2(float(wx), float(wz)) + 0.5) / cellsF;
    float line = snowField.SampleLevel(float3(uv, 3.0), 0.0).x;
    bool bare = (above < line) || (line >= 9000.0);
    if (bare && above < 9000.0) return 0.0;
    float upperPack = readSnowRung(uv, upper);
    if (bare) return upperPack;
    if (line > low) {
        return (high > line) ? (upperPack * (above - line) / max(high - line, 1e-3)) : upperPack;
    }
    return lerp(readSnowRung(uv, upper - 1), upperPack, (above - low) / max(high - low, 1e-3));
}

float evalSnowShare(float3 worldPos, float normalY) {
    float slopeMask = smoothstep(0.4, 0.9, normalY);
    if (uShadow.snowGrid.z < 0.5) {
        return saturate(uShadow.shadowParams.w) * slopeMask;
    }
    float sea = uShadow.snowGrid.w;
    if (worldPos.y < sea) return 0.0;
    float above = clamp(worldPos.y - sea, 0.0, 9000.0);
    int upper = 1;
    [unroll]
    for (int r = 1; r < 11; ++r) {
        if (kSnowHeights[r] < above) upper++;
    }
    float low = kSnowHeights[upper - 1];
    float high = kSnowHeights[upper];
    float x = uShadow.snowPlace.x + worldPos.x * uShadow.snowGrid.x;
    float z = uShadow.snowPlace.y + worldPos.z * uShadow.snowGrid.x;
    float fx = floor(x);
    float fz = floor(z);
    int bx = int(fx) + int(uShadow.snowPlace.z);
    int bz = int(fz) + int(uShadow.snowPlace.w);
    float cellsF = uShadow.snowGrid.y;
    float ax = x - fx;
    float az = z - fz;
    float m00 = evalSnowCell(bx,     bz,     cellsF, above, upper, low, high);
    float m10 = evalSnowCell(bx + 1, bz,     cellsF, above, upper, low, high);
    float m01 = evalSnowCell(bx,     bz + 1, cellsF, above, upper, low, high);
    float m11 = evalSnowCell(bx + 1, bz + 1, cellsF, above, upper, low, high);
    float mass = lerp(lerp(m00, m10, ax), lerp(m01, m11, ax), az);
    // CoverMass = 20 kg/m^2 hides bare ground completely (matching @game/src/snow/constant/cover.ts).
    return saturate(mass / 20.0) * slopeMask;
}

// Broad multi-octave world-anchored terrain variation matching groundTone.ts.
float ashCoverAt(float3 worldPos, float normalY) {
    if (uShadow.snowGrid.z <= 1.0 || normalY < 0.15 || worldPos.y < uShadow.snowGrid.w) return 0.0;
    float cells = uShadow.snowGrid.y;
    float2 parent = uShadow.snowPlace.xy + uShadow.snowPlace.zw + worldPos.xz * uShadow.snowGrid.x + 0.5;
    float2 sampleAt = (parent - 0.5 * cells) * uShadow.snowGrid.z + 0.5 * cells - 0.5;
    float2 margin = min(sampleAt + 0.5, cells - 0.5 - sampleAt);
    float fade = saturate(min(margin.x, margin.y));
    if (fade <= 0.0) return 0.0;
    float2 texel = floor(sampleAt);
    float2 uv = (texel + 0.5) / cells;
    float stepUV = 1.0 / cells;
    float2 t = frac(sampleAt);
    float bottom = lerp(snowField.SampleLevel(float3(uv, 3.0), 0.0).y,
                        snowField.SampleLevel(float3(uv + float2(stepUV, 0.0), 3.0), 0.0).y, t.x);
    float top = lerp(snowField.SampleLevel(float3(uv + float2(0.0, stepUV), 3.0), 0.0).y,
                     snowField.SampleLevel(float3(uv + stepUV, 3.0), 0.0).y, t.x);
    float dose = lerp(bottom, top, t.y);
    return (1.0 - exp(-3.0 * dose)) * fade * smoothstep(0.15, 0.9, normalY);
}

float3 evalGroundTone(float3 baseColor, float3 p, float loose) {
    float s1 = groundHash(floor(p * 0.125)) - 0.5;
    float s2 = groundHash(floor(p * 0.025)) - 0.5;
    float s3 = groundHash(floor(p * 0.004)) - 0.5;
    float v = s1 * 0.07 + s2 * 0.10 + s3 * 0.09;
    float gain = lerp(1.0, 1.25, loose);
    return max(baseColor * (1.0 + v * gain), float3(0.01));
}

float4 meltAt(int2 index, int2 size, int layer = 0) {
    if (any(index < 0) || any(index >= size)) return float4(0.0);
    return meltField.SampleLevel(float3((float2(index) + 0.5) / float2(size), float(layer)), 0.0);
}

float4 moltenSkin(float3 point, float3 normal, float pixelSpan) {
    float cell = uSky.meltPlace.w;
    if (cell <= 0.0 || normal.y < -0.10) return float4(0.0);
    float2 at = (point.xz - uSky.meltPlace.xz) / cell;
    int2 index = int2(floor(at));
    int2 size = int2(uSky.meltShape.xy);
    float4 centre = meltAt(index, size);
    if (centre.y <= 0.001) return float4(0.0);
    float4 footprint = meltAt(index, size, 1);
    float2 f = frac(at);
    if (footprint.z > 0.0) {
        float2 toNativeCentre = (f - 0.5) * cell - footprint.xy;
        if (any(abs(toNativeCentre) >= footprint.z)) return float4(0.0);
        f = toNativeCentre / (2.0 * footprint.z) + 0.5;
    }

    // Sub-cell exposed cube steps fall within this terrain chart's support band.
    // A thin skin follows the real surface when the separately raised mesh is occluded.
    float clearance = point.y - (uSky.meltPlace.y + centre.x);
    float support = cell * 0.48f;
    float held = 1.0 - smoothstep(support * 0.70, support, max(-clearance, clearance - centre.y));
    if (held <= 0.001) return float4(0.0);
    float4 touching = float4(0.0);
    if (footprint.z <= 0.0) {
        touching = float4(meltAt(index + int2(-1, 0), size).y, meltAt(index + int2(0, -1), size).y,
                          meltAt(index + int2(1, 0), size).y, meltAt(index + int2(0, 1), size).y);
    }
    float4 edge = lerp(float4(f.x, f.y, 1.0 - f.x, 1.0 - f.y), float4(1.0), step(0.001, touching));
    float lip = min(min(edge.x, edge.y), min(edge.z, edge.w));
    if (footprint.w > 0.0) lip = min(lip, lavaBankClearance(f, uint(footprint.w), centre.y));
    held *= smoothstep(0.0, 0.085, lip);
    if (held <= 0.001) return float4(0.0);
    float2 meanVelocity = uSky.meltShape.zw;
    float2 velocity = meanVelocity * (centre.w / max(length(meanVelocity), 0.02));
    float3 colour = lavaRadiance(uSky, point, normal, point + uCube.grainAnchor.xyz,
                                 centre.z, velocity, uSky.skySideAndTime.w, pixelSpan, uCube.eyeAndRadius.xyz);
    return float4(colour, held);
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

    // Authoritative 1/16 granular mixture blending (e.g. Snow + Soil, Sand + VolcanicAsh):
    // preserves minority constituent color with sub-voxel granular mottling.
    uint ashId = uint(uCube.scaleAndClip.w);
    uint surfMixClass = faceSurfaceMixClass(i.faceZW);
    if (surfMixClass > 0u) {
        float3 secCol = uPalette.colors[ashId].rgb;
        if (surfMixClass == 1u) secCol = float3(0.84, 0.88, 0.93);      // Snow
        else if (surfMixClass == 2u) secCol = float3(0.24, 0.18, 0.12); // Soil / mud
        else if (surfMixClass == 3u) secCol = float3(0.68, 0.58, 0.40); // Sand
        else if (surfMixClass == 5u) secCol = float3(0.35, 0.28, 0.21); // Clay / silt
        else if (surfMixClass == 6u) secCol = float3(0.18, 0.30, 0.12); // Moss
        else if (surfMixClass == 7u) secCol = float3(0.42, 0.40, 0.37); // Gravel
        float3 mc4 = floor(cell * 4.0);
        float mNoise = groundHash(mc4 - repeat * 4.0 * floor(mc4 / (repeat * 4.0)) + float3(19.0, 3.0, 11.0));
        float detailFade = 1.0 - smoothstep(0.06, 0.25, pixel);
        float mixWeight = saturate(0.34 + ((own - 0.5) * 0.22 + (mNoise - 0.5) * 0.24) * detailFade);
        bare = lerp(bare, secCol * (tone * 0.55 + 0.45), mixWeight);
    }

    // Per-cell altitude-gated alpine snowpack (1:1 with SnowLadder + snowLine).
    float snowShare = matId == ashId ? 0.0 : evalSnowShare(i.worldPos, normal.y);
    float3 snowCol = float3(0.84, 0.88, 0.93) * (tone * 0.25 + 0.75);
    float3 ground = lerp(bare, snowCol, snowShare);
    if (lvl > 0u && matId != ashId) {
        ground = lerp(ground, uPalette.colors[ashId].rgb * tone, ashCoverAt(i.worldPos, normal.y));
    }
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
    float lit = (ndl > 0.0) ? (evalSunShadow(i.worldPos, normal, range) * evalCloudShadow(i.worldPos)
                * volcanicSunTrans(uSky.volcano, i.worldPos, uSky.sunDirAndEclipse.xyz)) : 0.0;

    float3 light = evalFaceLight(uSky, normal, open, lit)
                 + evalFlashlight(uSky, i.worldPos, normal) * (1.0 - uSky.sunDiscAndPlain.w)
                 + (volcanicIrradiance(uSky.volcano, i.worldPos, normal) + lavaIrradiance(uSky, i.worldPos, normal)) * open;

    // Physical pore moisture (authoritative per-cell SurfaceCover moisture + far coastal swash):
    // Lekner & Dorf (1988) / Twomey et al. (1986) porosity darkening + water-film Fresnel sheen.
    float surfMoisture = faceSurfaceMoisture(i.faceZW);
    float totalWetDamp = surfMoisture;
    float totalWetGloss = smoothstep(0.36, 0.92, surfMoisture) * smoothstep(0.10, 0.45, normal.y);
    if (uShadow.shoreGrid.w > 0.5 && uSky.sunDiscAndPlain.w < 0.5) {
        float hAboveSea = i.worldPos.y - uShadow.shoreWave.x;
        if (hAboveSea > -3.5 && hAboveSea < 4.5) {
            float2 suv = (i.worldPos.xz - uShadow.shoreGrid.xy) * uShadow.shoreGrid.z;
            float sEdge = min(min(suv.x, 1.0 - suv.x), min(suv.y, 1.0 - suv.y));
            if (sEdge > 0.0) {
                // Sample coastal slope & bathymetry from layer 0 of waterFlowTex (nearestClamp manual bilinear).
                float2 gc = clamp(suv * 64.0 - 0.5, float2(0.0), float2(62.999));
                float2 i0 = floor(gc);
                float2 f = gc - i0;
                float4 s00 = waterFlowTex.SampleLevel(float3((i0 + 0.5) / 64.0, 0.0), 0.0);
                float4 s10 = waterFlowTex.SampleLevel(float3((min(i0 + float2(1.0, 0.0), float2(63.0)) + 0.5) / 64.0, 0.0), 0.0);
                float4 s01 = waterFlowTex.SampleLevel(float3((min(i0 + float2(0.0, 1.0), float2(63.0)) + 0.5) / 64.0, 0.0), 0.0);
                float4 s11 = waterFlowTex.SampleLevel(float3((min(i0 + float2(1.0, 1.0), float2(63.0)) + 0.5) / 64.0, 0.0), 0.0);
                float4 sInfo = lerp(lerp(s00, s10, f.x), lerp(s01, s11, f.x), f.y);
                float slopeMag = length(sInfo.yz);
                float nearCoast = smoothstep(-2.8, 0.25, sInfo.x) * smoothstep(0.0, 0.06, sEdge);
                float Hs = max(uShadow.shoreWave.y, 0.12);
                // Stockdon et al. (2006) 2% wave run-up + capillary fringe, gently modulated by receding swash oscillation.
                float runup = clamp(0.32 + Hs * (0.48 + 0.42 * min(slopeMag, 0.65)), 0.38, 2.35);
                float2 swashXZ = i.worldPos.xz + uCube.grainAnchor.xz;
                float swashPulse = 0.14 * saturate(Hs * 0.85) * sin(uShadow.shoreWave.z * 0.85 + dot(swashXZ, float2(0.11, 0.07)));
                float dampBand = runup + 0.35 + swashPulse;
                float glossBand = runup * 0.62 + swashPulse;
                float lowerFade = smoothstep(-3.5, -1.2, hAboveSea);
                float wetDamp = (1.0 - smoothstep(-0.10, dampBand, hAboveSea)) * lowerFade * nearCoast * (1.0 - snowShare);
                float wetGloss = (1.0 - smoothstep(-0.08, max(0.18, glossBand), hAboveSea))
                               * smoothstep(-0.25, 0.02, hAboveSea) * smoothstep(0.10, 0.45, normal.y)
                               * nearCoast * (1.0 - snowShare);
                totalWetDamp = max(totalWetDamp, wetDamp);
                totalWetGloss = max(totalWetGloss, wetGloss);
            }
        }
    }
    float3 wetSpec = float3(0.0);
    if (totalWetDamp > 0.005 && uSky.sunDiscAndPlain.w < 0.5) {
        // Lekner & Dorf (1988) / Twomey (1986) internal total-reflection darkening in wet pores.
        float darkFactor = lerp(0.66, 0.44, loose);
        albedo *= lerp(1.0, darkFactor, totalWetDamp);
        if (totalWetGloss > 0.01 && range < 260.0) {
            float3 toEyeW = -fromEye / max(range, 1e-4);
            float ndv = saturate(dot(normal, toEyeW));
            float fresnelW = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);
            float3 reflDir = reflect(-toEyeW, normal);
            float3 skyRefl = evalSkyRadiance(uSky, normalize(float3(reflDir.x, max(reflDir.y, 0.02), reflDir.z)));
            float sunSpec = pow(max(dot(reflDir, uSky.sunDirAndEclipse.xyz), 0.0), lerp(56.0, 28.0, loose)) * lit;
            float distFadeW = 1.0 - smoothstep(110.0, 260.0, range);
            wetSpec = (skyRefl * fresnelW * 0.72 + uSky.sunLightAndExp.rgb * (sunSpec * (0.18 + 0.82 * fresnelW) * 0.48))
                    * totalWetGloss * distFadeW * open;
        }
    }

    bool moltenRock = faceMolten(i.faceZW);
    bool isMagma = moltenRock || ((uCube.grainAnchor.w >= 0.0) && (matId == uint(uCube.grainAnchor.w)));
    uint thermalCode = faceThermal(i.faceZW);
    float spanM = pixel * max(edge, yEdge);
    float3 radiance = albedo * light * INV_PI + wetSpec;
    if (thermalCode > 0u) {
        // Per-voxel / per-cube physical blackbody incandescence directly from the 6-bit thermal code
        // (zero stretched world-noise cheat across vertical walls or viewing angles; NIST SP 250-43).
        float voxelK = 500.0 + float(thermalCode - 1u) * (1302.0 / 62.0);
        float cellVar = 0.86 + 0.28 * own;
        float3 darkCrust = lerp(float3(0.036, 0.031, 0.030), pal.rgb * 0.42, 0.30) * cellVar;
        // Molten rock always uses dark glassy basalt crust; cooling solid rock blends smoothly from
        // natural rock albedo into dark volcanic crust across [540..780 K] so heated primordial crust
        // slabs match adjacent lava without sunlit olive-green contour lines.
        float crustBlend = isMagma ? 1.0 : smoothstep(540.0, 780.0, voxelK);
        float3 thermalAlbedo = lerp(albedo, darkCrust, crustBlend);
        float3 baseLit = thermalAlbedo * light * INV_PI + wetSpec * (1.0 - crustBlend);
        // Subtle glassy obsidian Fresnel sheen on cool crust + warm crimson rim bounce near glowing voxels.
        float3 toEyeL = -fromEye / max(range, 1e-4);
        float ndvL = saturate(dot(normal, toEyeL));
        float crustMask = (1.0 - smoothstep(820.0, 1280.0, voxelK)) * crustBlend;
        float fresnelL = (0.03 + 0.97 * pow(1.0 - ndvL, 5.0)) * smoothstep(0.15, 0.70, abs(normal.y)) * crustMask;
        float3 reflL = reflect(-toEyeL, normal);
        float3 obsidianSpec = evalSkyRadiance(uSky, normalize(float3(reflL.x, max(reflL.y, 0.04), reflL.z)))
                            * (fresnelL * 0.16 * open);
        float rimHeat = smoothstep(610.0, 960.0, voxelK) * crustMask;
        float3 emberRim = float3(0.18, 0.016, 0.001) * (rimHeat * open);
        float glow = smoothstep(690.0, 1020.0, voxelK);
        float3 incand = lavaBlackbody(voxelK) * (glow * (0.80 + 0.20 * open) * (0.92 + 0.08 * cellVar));
        float3 thermalRad = (baseLit + obsidianSpec + emberRim) * (1.0 - 0.85 * smoothstep(940.0, 1400.0, voxelK)) + incand;
        radiance = lerp(thermalRad, float3(0.16), uSky.sunDiscAndPlain.w);
    } else if (isMagma) {
        float temperature = uSky.lavaLightMeta.y > 0.0 ? uSky.lavaLightMeta.y : 1700.0;
        radiance = lavaRadiance(uSky, i.worldPos, normal, i.worldPos + uCube.grainAnchor.xyz,
                               temperature, float2(0.0), uSky.skySideAndTime.w, spanM, uCube.eyeAndRadius.xyz, 1.0, pal.rgb);
    }
    float4 skin = moltenSkin(i.worldPos, normal, spanM);
    radiance = lerp(radiance, skin.rgb, skin.a);

    return float4(airFade(uSky, radiance, fromEye / max(range, 1e-4), range), 1.0);
}
