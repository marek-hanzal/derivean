// Cohesive 1:1 Slang port of DeRivean underwater.ts (423 lines):
// Per-pixel 3D near-plane curved waterline (`evalOceanSurfaceY`), bidirectional 8-tap IGN Vogel-disk dive/emerge/seam
// blur, Snell-refracted seabed caustics, 12-step terrain- & cloud-shadowed volumetric god-rays (Petzold Mie g=0.78),
// anisotropic Beer-Lambert photic/twilight/abyss visibility, volumetric underwater flashlight beam, and meniscus ribbon.
import Common;
import Atmosphere;
import WaterWaves;

struct UnderwaterUniforms {
    float4 camRight;     // xyz = right, w = tanHalfFovX
    float4 camUp;        // xyz = up, w = tanHalfFovY
    float4 camFwd;       // xyz = forward, w = nearPlane m
    float4 eyeWorld;     // xyz = world eye m, w = aspect
    float4 renderOrigin; // xyz = renderOrigin world m, w = unused
    float4 waterMeta;    // x = flatVoxelWaterY (-1e9), y = eyeDepthCenter m, z = waveTime s, w = waterMode (0/1/2)
    float4 blurMeta;     // x = diveBlur, y = emergeBlur, z = aspect, w = rayGain
    float4 shoreInfo;    // x = bedDepth m, y = saline, w = hasShore [0/1]
    float4 auroraUnder;  // rgb = aurora tint, w = strength
};

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;
    float4 shadowParams;
    float4 cloudPlace0;
    float4 cloudPlace1;
    float4 cloudBeyond;
    float4 snowPlace;
    float4 snowGrid;
    float4 shoreGrid;
    float4 shoreWave;
};

[[vk::binding(0, 3)]] ConstantBuffer<UnderwaterUniforms> uUw : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky       : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<WaveUniforms> uWave     : register(b2, space3);
[[vk::binding(3, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b3, space3);

[[vk::binding(0, 2)]] Sampler2D sceneTex     : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D sceneDepth   : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D shadowMap0   : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D shadowMap1   : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D shadowMap2   : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D shadowMap3   : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D cloudShadow0 : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D cloudShadow1 : register(t7, space2) : register(s7, space2);

struct FSIn {
    float4 svPos : SV_Position;
    float2 uv    : TEXCOORD0;
};

float2 uwHash2(float2 p) {
    float3 p3 = frac(float3(p.xyx) * float3(0.1031, 0.1030, 0.0973));
    p3 += dot(p3, p3.yzx + 33.33);
    return frac((p3.xx + p3.yz) * p3.zy);
}

float3 uwHash3(float3 p) {
    float3 q = frac(p * float3(0.1031, 0.1030, 0.0973));
    q += dot(q, q.yxz + 33.33);
    return frac((q.xxy + q.yxx) * q.zyx);
}

float uwSmoothNoise(float2 p) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    float a = uwHash2(i).x;
    float b = uwHash2(i + float2(1.0, 0.0)).x;
    float c = uwHash2(i + float2(0.0, 1.0)).x;
    float d = uwHash2(i + float2(1.0, 1.0)).x;
    return lerp(lerp(a, b, u.x), lerp(c, d, u.x), u.y);
}

float uwCausticWeb(float2 uv, float t) {
    float2 p = uv * 1.12;
    float acc = 0.0;
    float amp = 0.55;
    float2x2 rot = float2x2(0.80, -0.60, 0.60, 0.80);
    for (int i = 0; i < 3; ++i) {
        float fi = float(i);
        float2 drift = float2(t * (0.42 + fi * 0.14), -t * (0.31 - fi * 0.11));
        float w = sin(p.x + cos(p.y * 1.15 + drift.x) * 1.55 + drift.y)
                + cos(p.y + sin(p.x * 1.08 - drift.y) * 1.55 - drift.x);
        acc += exp(-abs(w) * 2.5) * amp;
        p = mul(rot, p) * 1.48 + float2(w * 0.40, -w * 0.34);
        amp *= 0.58;
    }
    return pow(clamp(acc, 0.0, 1.35), 1.85) * 0.68;
}

float uwBeamPattern(float2 xz, float t) {
    float2 drift = float2(t * 0.22, -t * 0.16);
    float2 warp = float2(
        uwSmoothNoise(xz * 0.24 + drift),
        uwSmoothNoise(xz * 0.24 - drift + float2(13.7, 5.9))) * 1.35;
    float n1 = uwSmoothNoise(xz * 0.56 + warp - drift * 1.3);
    float n2 = uwSmoothNoise(xz * 1.28 - warp * 0.55 + drift * 2.0 + float2(7.3, 19.1));
    float pocket = saturate(n1 * 0.66 + n2 * 0.44);
    return pow(smoothstep(0.45, 0.94, pocket), 2.1) * 1.95;
}

float3 uwLensBlur(float2 at, float2 radiusUv, float ign) {
    float3 acc = sceneTex.SampleLevel(at, 0.0).rgb * 0.20;
    float wSum = 0.20;
    float baseAng = ign * TWO_PI;
    for (int i = 0; i < 8; ++i) {
        float fi = float(i) + 0.5;
        float r = sqrt(fi / 8.0);
        float ang = fi * 2.39996323 + baseAng;
        float2 off = float2(cos(ang), sin(ang)) * r * radiusUv;
        float w = 1.0 - 0.35 * r;
        acc += sceneTex.SampleLevel(clamp(at + off, float2(0.002), float2(0.998)), 0.0).rgb * w;
        wSum += w;
    }
    return acc / wSum;
}

float3 uwDownwelling(float3 waterAbsorb, float depthM) {
    float d = max(depthM, 0.0);
    float3 kShallow = float3(
        waterAbsorb.r * 0.44,
        clamp(waterAbsorb.g, 0.042, 0.110) * 0.36,
        clamp(waterAbsorb.b, 0.032, 0.100) * 0.34);
    float3 kDeep = float3(
        waterAbsorb.r * 0.42,
        clamp(waterAbsorb.g, 0.038, 0.072) * 0.32,
        clamp(waterAbsorb.b, 0.032, 0.058) * 0.30);
    float3 kDown = lerp(kShallow, kDeep, smoothstep(10.0, 45.0, d));
    return exp(-kDown * d);
}

float uwCascadeTap(Sampler2D smap, float4x4 mat, float3 renderPos) {
    float4 clip = mul(mat, float4(renderPos, 1.0));
    float3 ndc = clip.xyz / max(abs(clip.w), 1e-6);
    float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.02 || uv.x > 0.98 || uv.y < 0.02 || uv.y > 0.98 || ndc.z <= 0.0 || ndc.z >= 1.0) return 1.0;
    float d = smap.SampleLevel(uv, 0.0).r;
    return (ndc.z <= d + uShadow.shadowParams.y) ? 1.0 : 0.0;
}

float uwSunLit(float3 renderPos, float range) {
    if (uShadow.shadowParams.z < 0.5) return 1.0;
    if (range < uShadow.cascadeSplits.x) return uwCascadeTap(shadowMap0, uShadow.lightViewProj[0], renderPos);
    if (range < uShadow.cascadeSplits.y) return uwCascadeTap(shadowMap1, uShadow.lightViewProj[1], renderPos);
    if (range < uShadow.cascadeSplits.z) return uwCascadeTap(shadowMap2, uShadow.lightViewProj[2], renderPos);
    if (range < uShadow.cascadeSplits.w) return uwCascadeTap(shadowMap3, uShadow.lightViewProj[3], renderPos);
    return 1.0;
}

float uwCloudVis(float3 renderPos, float3 sunDir) {
    if (sunDir.y <= 0.005 || uShadow.cloudPlace1.z <= 0.0) return uShadow.cloudBeyond.x;
    float slant = 1.0 / max(sunDir.y, 0.12);
    if (uShadow.cloudPlace0.z > 0.0) {
        float2 uv0 = (renderPos.xz - sunDir.xz * ((renderPos.y - uShadow.cloudPlace0.w) * slant) - uShadow.cloudPlace0.xy)
                   / uShadow.cloudPlace0.z + 0.5;
        if (all(uv0 > float2(0.03)) && all(uv0 < float2(0.97))) return cloudShadow0.SampleLevel(uv0, 0.0).r;
    }
    float2 uv1 = (renderPos.xz - sunDir.xz * ((renderPos.y - uShadow.cloudPlace1.w) * slant) - uShadow.cloudPlace1.xy)
               / uShadow.cloudPlace1.z + 0.5;
    if (all(uv1 > float2(0.03)) && all(uv1 < float2(0.97))) return cloudShadow1.SampleLevel(uv1, 0.0).r;
    return uShadow.cloudBeyond.x;
}

float3 uwFlashBeam(float3 eyeWorld, float3 renderOrigin, float3 rayDir, float hitDist, float localWaterY,
                   float3 beamAbsorb, float3 waterScatter, float ign, float t) {
    float power = uSky.flashDir.w;
    if (power <= 0.001) return float3(0.0);
    float maxRange = min(hitDist, min(uSky.flashOrigin.w * 0.65, 90.0));
    if (maxRange <= 0.35) return float3(0.0);
    float innerCos = uSky.flashCone.x;
    float outerCos = uSky.flashCone.y;
    float refDist = max(uSky.flashCone.z * 0.50, 5.5);
    float softOuter = max(outerCos - 0.06, 0.25);
    float ds = (maxRange - 0.30) / 10.0;
    float3 scatterCol = max(waterScatter * 11.5, float3(0.035, 0.11, 0.16));
    float3 warmLed = float3(1.0, 0.96, 0.88);
    float effPower = min(power, 11.0);
    float3 acc = float3(0.0);
    for (int i = 0; i < 10; ++i) {
        float s = 0.30 + (float(i) + ign) * ds;
        float3 pWorld = eyeWorld + rayDir * s;
        if (pWorld.y >= localWaterY) break;
        float3 p = pWorld - renderOrigin;
        float3 toP = p - uSky.flashOrigin.xyz;
        float d = length(toP);
        float3 dir = toP / max(d, 1e-4);
        float cosA = dot(dir, uSky.flashDir.xyz);
        if (cosA > softOuter) {
            float spill = smoothstep(softOuter, innerCos, cosA);
            float hot = smoothstep(lerp(softOuter, innerCos, 0.42), innerCos, cosA);
            float beam = spill * 0.42 + hot * 0.58;
            float dNorm = d / refDist;
            float invSq = 1.0 / (dNorm * dNorm + 1.0);
            float nearSoft = smoothstep(0.35, 2.4, s);
            float farFade = smoothstep(maxRange, maxRange * 0.45, s);
            float3 twoWay = exp(-beamAbsorb * (d + s));
            float3 driftP = pWorld * 0.55 + float3(t * 0.08, -t * 0.04, t * 0.06);
            float3 cell = floor(driftP);
            float3 fracP = frac(driftP);
            float3 h = uwHash3(cell);
            float moteDist = length(fracP - (0.2 + 0.6 * h));
            float mote = smoothstep(0.17, 0.03, moteDist) * smoothstep(0.58, 0.98, h.z) * smoothstep(28.0, 3.0, s);
            acc += twoWay * (beam * invSq * nearSoft * farFade * (1.0 + mote * 1.4) * ds);
        }
    }
    return acc * warmLed * scatterCol * (effPower * 0.085);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    float2 at = i.uv;
    float3 airColor = sceneTex.SampleLevel(at, 0.0).rgb;
    float waterMode = uUw.waterMeta.w;
    float diveBlur = uUw.blurMeta.x;
    float emergeBlur = uUw.blurMeta.y;
    float aspect = max(uUw.blurMeta.z, 0.5);
    float rayGain = saturate(uUw.blurMeta.w);
    float ign = frac(52.9829189 * frac(dot(i.svPos.xy, float2(0.06711056, 0.00583715))));

    if (waterMode < 0.5 && emergeBlur <= 0.005) return float4(airColor, 1.0);
    if (waterMode < 0.5) {
        float2 rad = float2(0.014 / aspect, 0.018) * (emergeBlur * (0.55 + 0.45 * at.y));
        return float4(lerp(airColor, uwLensBlur(at, rad, ign), clamp(emergeBlur * 0.88, 0.0, 0.92)), 1.0);
    }

    float3 eyeWorld = uUw.eyeWorld.xyz;
    float3 renderOrigin = uUw.renderOrigin.xyz;
    float nearZ = uUw.camFwd.w;
    float3 viewVec = float3((at.x * 2.0 - 1.0) * uUw.camRight.w, (1.0 - at.y * 2.0) * uUw.camUp.w, -1.0);
    float viewScale = length(viewVec);
    float3 rayStep = uUw.camFwd.xyz + uUw.camRight.xyz * viewVec.x + uUw.camUp.xyz * viewVec.y;
    float3 rayDir = normalize(rayStep);
    float3 nearWorld = eyeWorld + rayStep * (nearZ * 1.06);

    // Exact per-pixel 3D curved waterline (fast path when deeply submerged > 65 cm).
    float localWaterY = uUw.waterMeta.x;
    if (waterMode < 1.5) {
        float maxWaveCrest = uWave.meta.w + uWave.meta.y + max(0.45, uWave.stats.x * 1.15) + 0.25;
        if (uUw.waterMeta.y > 0.65) {
            localWaterY = max(eyeWorld.y + uUw.waterMeta.y, uUw.waterMeta.x);
        } else if (uWave.stats.w < 0.5 && uWave.tsunamiOrigin.z < 0.5
                   && nearWorld.y > maxWaveCrest && nearWorld.y > uUw.waterMeta.x + 0.05) {
            localWaterY = min(maxWaveCrest, nearWorld.y - 0.1);
        } else {
            localWaterY = max(evalOceanSurfaceY(nearWorld.xz, uWave, uUw.shoreInfo), uUw.waterMeta.x);
        }
    }
    float signedDepth = localWaterY - nearWorld.y;

    if (signedDepth < -0.022) {
        if (emergeBlur > 0.005) {
            float2 rad = float2(0.014 / aspect, 0.018) * (emergeBlur * (0.55 + 0.45 * at.y));
            return float4(lerp(airColor, uwLensBlur(at, rad, ign), clamp(emergeBlur * 0.88, 0.0, 0.92)), 1.0);
        }
        return float4(airColor, 1.0);
    }

    float pxDepth = max(signedDepth, 0.0);
    float t = uUw.waterMeta.z;
    float rawD = sceneDepth.SampleLevel(at, 0.0).r;
    bool isSolid = rawD > 1e-9;

    float hitDist = 260.0;
    if (isSolid) {
        float zLin = nearZ / rawD;
        hitDist = min(zLin * viewScale, 260.0);
    } else if (rayDir.y > 0.04) {
        hitDist = min(max(pxDepth, 0.04) / rayDir.y, 260.0);
    }
    float3 hitWorld = eyeWorld + rayDir * hitDist;

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float3 sunColor = uSky.sunLightAndExp.rgb;
    float3 skyLight = uSky.skyAmbientAndSea.rgb;
    float3 waterAbsorb = uUw.shoreInfo.y > 0.5 ? uWave.absorption.rgb : uWave.freshAbsorption.rgb;
    float3 waterScatter = uUw.shoreInfo.y > 0.5 ? uWave.scatter.rgb : uWave.freshScatter.rgb;

    // True Snell's Law sunlight refraction entering water (eta = 0.75 -> 48.6° critical cone).
    float sunElev = max(sunDir.y, 0.0);
    float2 sinAirXZ = sunDir.xz * 0.75;
    float cosWater = sqrt(max(1.0 - dot(sinAirXZ, sinAirXZ), 0.4375));
    float3 sunUnder = normalize(float3(sinAirXZ.x, cosWater, sinAirXZ.y));
    float fSun = pow(1.0 - saturate(sunElev), 5.0);
    float lightVis = (1.0 - 0.96 * fSun) * smoothstep(0.01, 0.16, sunDir.y);
    float auStr = uUw.auroraUnder.w;
    float3 auCol = uUw.auroraUnder.rgb * auStr;

    float eyeSurfVis = 0.0;
    float eyeCloudVis = 1.0;
    if (lightVis > 0.01) {
        float3 ePos = float3(eyeWorld.x, localWaterY + 0.15, eyeWorld.z) - renderOrigin;
        eyeCloudVis = uwCloudVis(ePos, sunDir);
        if (eyeCloudVis > 0.01) eyeSurfVis = uwSunLit(ePos, 1.0) * eyeCloudVis;
    }

    // Partial-screen optical defocus blur (diveBlur + contact waterline lineBlur).
    float underMask = smoothstep(-0.004, 0.005, signedDepth);
    float lineBlur = exp(-pow(signedDepth / 0.014, 2.0)) * 0.72;
    float subBlurAmt = saturate(max(diveBlur * underMask, lineBlur));
    float3 baseWater = airColor;
    if (subBlurAmt > 0.015) {
        float2 bRad = float2(0.016 / aspect, 0.018) * subBlurAmt;
        baseWater = lerp(airColor, uwLensBlur(at, bRad, ign), subBlurAmt * 0.85);
    }

    // 1. Snell-refracted seabed caustics (strictly terrain- & cloud-shadowed).
    float3 shaded = baseWater;
    if (isSolid && hitDist < 42.0 && (lightVis > 0.01 || auStr > 0.02)) {
        float hitDepth = max(0.0, localWaterY - hitWorld.y);
        if (hitDepth > 0.25 && hitDepth < 22.0) {
            float cFade = exp(-hitDepth * 0.12) * (1.0 - smoothstep(16.0, 42.0, hitDist)) * smoothstep(0.25, 0.55, hitDepth);
            if (lightVis > 0.01) {
                float2 cUv = hitWorld.xz + sunUnder.xz * (hitDepth / sunUnder.y);
                float3 cSurf = float3(cUv.x, localWaterY + 0.15, cUv.y) - renderOrigin;
                float cDirect = smoothstep(0.14, 0.82, uwCloudVis(cSurf, sunDir)) * uwSunLit(cSurf, hitDist);
                if (cDirect > 0.01) {
                    shaded += baseWater * sunColor * (uwCausticWeb(cUv, t) * cFade * lightVis * rayGain * cDirect * 0.42);
                }
            }
            if (auStr > 0.02) {
                shaded += baseWater * auCol * (uwCausticWeb(hitWorld.xz * 0.85, t * 0.85 + 2.3) * cFade * 0.36);
            }
        }
    }

    // 2. 12-step volumetric crepuscular god-rays (Petzold Mie g=0.78 converging into Snell's Window).
    float3 godRays = float3(0.0);
    if ((lightVis > 0.01 || auStr > 0.02) && pxDepth < 55.0) {
        float marchEnd = min(hitDist, 18.0);
        float ds = marchEnd / 12.0;
        float cosSun = dot(rayDir, sunUnder);
        float g = 0.78;
        float hg = (1.0 - g * g) / pow(max(0.08, 1.0 + g * g - 2.0 * g * cosSun), 1.5);
        float fwdCone = smoothstep(0.05, 0.78, cosSun) * smoothstep(-0.18, 0.22, rayDir.y);
        float phaseGain = min(hg, 10.0) * fwdCone * 0.0065;
        float auPhase = smoothstep(-0.08, 0.45, rayDir.y) * 0.055;

        float3 sunAccum = float3(0.0);
        float3 auAccum = float3(0.0);
        float shaftCloud = smoothstep(0.14, 0.82, eyeCloudVis);
        bool wantSunShafts = (lightVis > 0.01) && (phaseGain > 0.0005) && (shaftCloud > 0.01);
        if (wantSunShafts || auStr > 0.02) {
            for (int k = 0; k < 12; ++k) {
                float s = (float(k) + ign) * ds;
                float3 p = eyeWorld + rayDir * s;
                if (p.y >= localWaterY) break;
                float dBelow = localWaterY - p.y;
                if (dBelow > 34.0) continue;
                float3 atten = exp(-waterAbsorb * (dBelow * 0.65 + s * 0.55)) * exp(-dBelow * 0.105) * exp(-s * 0.13) * smoothstep(0.12, 1.1, s);
                if (wantSunShafts) {
                    float2 surfXZ = p.xz + sunUnder.xz * (dBelow / sunUnder.y);
                    float3 surfPos = float3(surfXZ.x, localWaterY + 0.15, surfXZ.y) - renderOrigin;
                    float surfVis = shaftCloud * uwSunLit(surfPos, s + dBelow);
                    if (surfVis > 0.01) sunAccum += atten * (uwBeamPattern(surfXZ, t) * surfVis * ds);
                }
                if (auStr > 0.02) {
                    auAccum += atten * (uwBeamPattern((p.xz + float2(0.08, 0.08) * dBelow) * 0.92, t * 0.78 + 3.7) * ds);
                }
            }
        }
        float3 shaftTint = lerp(float3(0.28, 0.92, 0.96), float3(0.88, 0.98, 1.0), 0.45);
        godRays = sunAccum * sunColor * shaftTint * (phaseGain * lightVis * rayGain) + auAccum * auCol * auPhase;
    }

    // 3. Anisotropic Beer-Lambert underwater visibility, depth-darkening & underwater flashlight beam.
    float3 ambientSea = skyLight * 0.50 + sunColor * (sunElev * 0.44 * eyeSurfVis) + auCol * 0.45;
    float fogDepth = max(0.0, pxDepth - rayDir.y * min(hitDist * 0.48, 45.0));
    float3 waterFog = (waterScatter * 5.6 * ambientSea + auCol * float3(0.015, 0.048, 0.040)) * uwDownwelling(waterAbsorb, fogDepth);
    float3 horizAbsorb = float3(waterAbsorb.r * 0.52, min(waterAbsorb.g, 0.115) * 0.56, min(waterAbsorb.b, 0.105) * 0.58);

    float bedDepth = max(0.0, localWaterY - hitWorld.y - 0.35);
    float3 bedDepthLight = (isSolid && bedDepth > 0.0) ? uwDownwelling(waterAbsorb, bedDepth) : float3(1.0);

    float flashKeep = 0.0;
    float flashTransBoost = 0.0;
    if (uSky.flashDir.w > 0.001 && isSolid && hitDist < uSky.flashOrigin.w) {
        float3 toHit = (hitWorld - renderOrigin) - uSky.flashOrigin.xyz;
        float fDist = length(toHit);
        float fCos = dot(toHit / max(fDist, 1e-4), uSky.flashDir.xyz);
        if (fCos > uSky.flashCone.y) {
            float fSpill = smoothstep(uSky.flashCone.y, uSky.flashCone.x, fCos);
            float fHot = smoothstep(lerp(uSky.flashCone.y, uSky.flashCone.x, 0.35), uSky.flashCone.x, fCos);
            float fBeam = fSpill * 0.36 + fHot * 0.64;
            float fNorm = fDist / max(uSky.flashCone.z, 1.0);
            float fEdge = smoothstep(uSky.flashOrigin.w, uSky.flashOrigin.w * 0.55, fDist);
            float outLum = dot(exp(-horizAbsorb * fDist), float3(0.2126, 0.7152, 0.0722));
            float flashIrr = uSky.flashDir.w * fBeam * (1.0 / (fNorm * fNorm + 1.0)) * fEdge * outLum;
            float localLum = max(dot(ambientSea * bedDepthLight, float3(0.2126, 0.7152, 0.0722)) * 2.2, 0.08);
            flashKeep = saturate(flashIrr / (flashIrr + localLum));
            flashTransBoost = saturate(flashIrr * 0.85);
        }
    }

    float3 litShaded = shaded;
    bool nearCeiling = !isSolid || (hitWorld.y > localWaterY - 2.6);
    if (isSolid && bedDepth > 0.0) {
        float emissiveGuard = smoothstep(1.3, 2.8, max(shaded.r, max(shaded.g, shaded.b)));
        litShaded = shaded * lerp(bedDepthLight, float3(1.0), max(flashKeep, emissiveGuard));
    }

    float dirExtScale = lerp(1.0 + max(-rayDir.y, 0.0) * 0.65 - max(rayDir.y, 0.0) * 0.24, 1.0, flashTransBoost);
    float3 trans = exp(-horizAbsorb * (hitDist * dirExtScale));
    float lookingUpSky = nearCeiling ? smoothstep(0.18, 0.60, rayDir.y) : 0.0;
    float3 effectiveTrans = lerp(trans, max(trans, exp(-horizAbsorb * (hitDist * 0.68))), lookingUpSky);

    float3 flashBeam = uwFlashBeam(eyeWorld, renderOrigin, rayDir, hitDist, localWaterY, horizAbsorb, waterScatter, ign, t);
    float3 underwaterCol = litShaded * effectiveTrans + waterFog * (1.0 - effectiveTrans) + godRays + flashBeam;

    float3 airOut = airColor;
    float airBlurAmt = max(emergeBlur * (0.55 + 0.45 * at.y), lineBlur * 0.85);
    if (airBlurAmt > 0.015) {
        float2 aRad = float2(0.015 / aspect, 0.018) * airBlurAmt;
        airOut = lerp(airColor, uwLensBlur(at, aRad, ign), airBlurAmt * 0.85);
    }

    float3 outCol = lerp(airOut, underwaterCol, underMask);
    // Subtle translucent refractive waterline meniscus ripple ribbon.
    float menTrough = exp(-pow((signedDepth - 0.0005) / 0.0028, 2.0));
    float menGlint = exp(-pow((signedDepth + 0.0022) / 0.0016, 2.0));
    float3 menDark = waterFog * 0.55 + waterScatter * ambientSea;
    float3 menEdge = (skyLight * 0.35 + sunColor * (sunElev * 0.28 * eyeSurfVis)) * float3(0.62, 0.88, 0.94);
    outCol = lerp(outCol, menDark, menTrough * 0.42) + menEdge * (menGlint * 0.16);
    return float4(outCol, 1.0);
}
