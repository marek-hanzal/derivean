import Common;
import Atmosphere;

struct CloudFragUniforms {
    float4 eyeWorldAndTime;    // xyz = world eye (m), w = elapsed time s
    float4 fieldOriginAndSpan; // xy = field origin XZ (m), z = field span (m), w = hasField [0/1]
    float4 bandLow;            // x = base m, y = top m, z = cover [0..1], w = windX
    float4 bandMid;            // x = base m, y = top m, z = cover [0..1], w = windZ
    float4 bandHigh;           // x = base m, y = top m, z = cover [0..1], w = heaping [0..1]
    float4 cameraParams;       // x = nearPlane, y = tanHalfFovY, z = aspect, w = frameIndex
    float4 camForward;         // xyz = camera forward unit vector, w = unused
    float4x4 invViewProj;
};

[[vk::binding(0, 3)]] ConstantBuffer<CloudFragUniforms> uCloud : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(0, 2)]] Sampler2D cloudFieldTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D sceneDepthTex : register(t1, space2) : register(s1, space2);

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

// Fast value noise & coprime non-tiling 3D fBm for natural wispy cumulus & cirrus (zero horizon checkerboard).
float hash31(float3 p) {
    p = frac(p * float3(0.1031, 0.1030, 0.0973));
    p += dot(p, p.yxz + 33.33);
    return frac((p.x + p.y) * p.z);
}

float noise3(float3 p) {
    float3 i = floor(p);
    float3 f = frac(p);
    f = f * f * (3.0 - 2.0 * f);
    float n000 = hash31(i + float3(0, 0, 0));
    float n100 = hash31(i + float3(1, 0, 0));
    float n010 = hash31(i + float3(0, 1, 0));
    float n110 = hash31(i + float3(1, 1, 0));
    float n001 = hash31(i + float3(0, 0, 1));
    float n101 = hash31(i + float3(1, 0, 1));
    float n011 = hash31(i + float3(0, 1, 1));
    float n111 = hash31(i + float3(1, 1, 1));
    float nx00 = lerp(n000, n100, f.x);
    float nx10 = lerp(n010, n110, f.x);
    float nx01 = lerp(n001, n101, f.x);
    float nx11 = lerp(n011, n111, f.x);
    return lerp(lerp(nx00, nx10, f.y), lerp(nx01, nx11, f.y), f.z);
}

float fbmCloud(float3 p) {
    float v = 0.0;
    float a = 0.52;
    // Coprime irrational-like scale jumps eliminate periodic horizon tiling completely.
    v += a * noise3(p);            p = p * 2.13 + float3(17.3, 5.1, 29.7); a *= 0.5;
    v += a * noise3(p);            p = p * 2.31 + float3(41.2, 13.7, 7.9); a *= 0.5;
    v += a * noise3(p);            p = p * 2.19 + float3(11.9, 23.4, 37.1); a *= 0.5;
    v += a * noise3(p);
    return v;
}

// Intersects ray starting at altitude `hEye` over sphere radius `R` with shell altitude `hShell`.
float2 intersectShell(float R, float hEye, float dirY, float hShell) {
    float r0 = R + hEye;
    float rs = R + hShell;
    float b = r0 * dirY;
    float c = r0 * r0 - rs * rs;
    float disc = b * b - c;
    if (disc < 0.0) return float2(-1.0, -1.0);
    float s = sqrt(disc);
    return float2(-b - s, -b + s);
}

float hgPhase(float cosTheta, float g) {
    float g2 = g * g;
    return (1.0 - g2) / (4.0 * PI * pow(max(0.05, 1.0 + g2 - 2.0 * g * cosTheta), 1.5));
}

float sampleCloudDensity(float3 worldPos, float hRel, float cover, float windX, float windZ, float t, bool cirrus) {
    if (cover <= 0.01 || hRel <= 0.0 || hRel >= 1.0) return 0.0;
    float2 drift = float2(windX, windZ) * (t * 0.55);
    float3 q = float3(worldPos.x - drift.x, worldPos.y, worldPos.z - drift.y);

    float profile = cirrus
        ? sin(hRel * PI)
        : smoothstep(0.0, 0.16, hRel) * smoothstep(1.0, 0.55, hRel);

    if (cirrus) {
        // Anisotropic wind-streaked high ice wisps (smooth Jacobian, zero smear).
        float2 wDir = normalize(float2(windX, windZ) + float2(0.01, 0.0));
        float2 wPerp = float2(-wDir.y, wDir.x);
        float2 stretched = float2(dot(q.xz, wDir) * 0.000055, dot(q.xz, wPerp) * 0.00018);
        float warp = noise3(float3(q.xz * 0.000035, 1.7)) * 1.4;
        float n = fbmCloud(float3(stretched.x + warp * 0.35, hRel * 1.6, stretched.y + warp * 0.55));
        float thr = lerp(0.80, 0.42, cover);
        return saturate((n - thr) / max(1.0 - thr, 0.08)) * profile * 0.0014;
    }

    // Broad macro + billowy cumulus domain warp.
    float macro = noise3(float3(q.xz * 0.000065, 3.1));
    float3 warp = float3(noise3(q * 0.00014 + 4.3) - 0.5, 0.0, noise3(q * 0.00014 + 19.1) - 0.5) * 950.0;
    float baseShape = fbmCloud((q + warp) * float3(0.00032, 0.00075, 0.00032));
    float detail = noise3(q * 0.00135 + float3(0.0, t * 0.02, 0.0));
    float field = baseShape * 0.78 + macro * 0.22 - (1.0 - detail) * 0.14 * (1.0 - profile * 0.5);
    float thr = lerp(0.76, 0.30, cover);
    float d = saturate((field - thr) / max(1.0 - thr, 0.12));
    return d * d * profile * 0.0068;
}

float4 sampleCoverMap(float2 worldXZ) {
    if (uCloud.fieldOriginAndSpan.w < 0.5) {
        return float4(uCloud.bandLow.z, uCloud.bandMid.z, uCloud.bandHigh.z, uCloud.bandHigh.w);
    }
    float span = max(uCloud.fieldOriginAndSpan.z, 1000.0);
    float2 uv = frac((worldXZ - uCloud.fieldOriginAndSpan.xy) / span);
    return cloudFieldTex.SampleLevel(uv, 0.0);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    if (uSky.sunDiscAndPlain.w > 0.5) return float4(0.0, 0.0, 0.0, 1.0);

    float3 dir = normalize(i.ray);
    float R = max(uSky.skyGlowAndRadius.w, 100000.0);
    float hEye = max(uSky.skyHorizonAndAlt.w, 0.0);

    // Reconstruct true Euclidean ray distance from reversed-Z depth (z = near / viewZ -> rayDist = viewZ / cosAngle).
    float rawDepth = sceneDepthTex.SampleLevel(i.uv, 0.0).r;
    float cosFwd = max(dot(dir, uCloud.camForward.xyz), 0.1);
    float maxDist = (rawDepth > 1e-9) ? ((uCloud.cameraParams.x / rawDepth) / cosFwd) : 140000.0;
    maxDist = min(maxDist, 140000.0);

    // Interleave starting jitter per pixel for smooth step integration.
    float jitter = frac(sin(dot(i.uv * float2(1297.3, 823.7), float2(12.9898, 78.233))) * 43758.5453);

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float cosSun = dot(dir, sunDir);
    float phase = lerp(hgPhase(cosSun, 0.72), hgPhase(cosSun, -0.25), 0.28) * 1.45 + 0.18;

    // Sunset/sunrise crimson-amber cloud light tint ("cervanky") + moonlit/aurora night glow.
    float sunDeg = asin(clamp(sunDir.y, -1.0, 1.0)) * (180.0 / PI);
    float twilightWarm = smoothstep(8.0, -0.5, sunDeg) * smoothstep(-6.5, -1.0, sunDeg);
    float3 warmTint = lerp(float3(1.0, 0.98, 0.95), float3(1.35, 0.34, 0.18), twilightWarm);
    float3 directCol = (uSky.sunLightAndExp.rgb * warmTint + float3(0.45, 0.10, 0.06) * twilightWarm * 0.45) * (1.0 - uSky.sunDirAndEclipse.w * 0.96);
    float3 ambCol = uSky.skyAmbientAndSea.rgb * 0.42 + uSky.skyHorizonAndAlt.rgb * 0.24
                  + float3(0.04, 0.26, 0.14) * (uSky.auroraParams.w * 0.28 * smoothstep(0.02, -0.08, sunDir.y));

    float3 totalLight = float3(0.0);
    float totalTrans = 1.0;

    // March 3 physical bands: Low Cumulus, Mid Altostratus, High Cirrus.
    for (int b = 0; b < 3; ++b) {
        if (totalTrans < 0.02) break;
        float hBase = (b == 0) ? uCloud.bandLow.x : ((b == 1) ? uCloud.bandMid.x : uCloud.bandHigh.x);
        float hTop  = (b == 0) ? uCloud.bandLow.y : ((b == 1) ? uCloud.bandMid.y : uCloud.bandHigh.y);
        bool isCirrus = (b == 2);

        float2 tB = intersectShell(R, hEye, dir.y, hBase);
        float2 tT = intersectShell(R, hEye, dir.y, hTop);

        float tStart = 0.0;
        float tEnd = 0.0;
        if (hEye < hBase) {
            if (dir.y <= -0.02 || tB.y <= 0.0) continue;
            tStart = max(tB.y, 0.0);
            tEnd = max(tT.y, tStart);
        } else if (hEye > hTop) {
            if (tT.x <= 0.0) continue;
            tStart = max(tT.x, 0.0);
            tEnd = (tB.x > 0.0) ? tB.x : tT.y;
        } else {
            tStart = 0.0;
            tEnd = (dir.y >= 0.0) ? max(tT.y, 0.0) : ((tB.x > 0.0) ? tB.x : tT.y);
        }

        tStart = min(tStart, maxDist);
        tEnd = min(tEnd, maxDist);
        float span = tEnd - tStart;
        if (span < 15.0) continue;

        int steps = isCirrus ? 6 : (b == 0 ? 18 : 10);
        float dt = span / float(steps);

        for (int s = 0; s < steps; ++s) {
            if (totalTrans < 0.02) break;
            float t = tStart + (float(s) + jitter) * dt;
            float3 p = uCloud.eyeWorldAndTime.xyz + dir * t;
            // True curved-Earth altitude above sea level.
            float rLocal = length(float3(p.x - uCloud.eyeWorldAndTime.x, R + hEye + (p.y - uCloud.eyeWorldAndTime.y), p.z - uCloud.eyeWorldAndTime.z));
            float hAlt = rLocal - R;
            float hRel = (hAlt - hBase) / max(hTop - hBase, 1.0);

            float4 cov = sampleCoverMap(p.xz);
            float bandCover = (b == 0) ? max(cov.r, uCloud.bandLow.z * 0.55)
                            : ((b == 1) ? max(cov.g, uCloud.bandMid.z * 0.45) : max(cov.b, uCloud.bandHigh.z * 0.50));
            float dens = sampleCloudDensity(p, hRel, bandCover, uCloud.bandLow.w, uCloud.bandMid.w, uCloud.eyeWorldAndTime.w, isCirrus);
            if (dens <= 1e-6) continue;

            // Curved-Earth solar horizon shadow shutoff at exact cloud altitude `hAlt` (high cirrus stays lit longer!).
            float horizonDip = -sqrt(max(hAlt, 0.0) * (2.0 * R + max(hAlt, 0.0))) / (R + max(hAlt, 0.0));
            float earthLit = smoothstep(horizonDip - 0.012, horizonDip + 0.022, sunDir.y);

            // 3-tap multi-scattering shadow march toward Sun.
            float sunTau = 0.0;
            float shStep = (hTop - hBase) * 0.22;
            for (int k = 1; k <= 3; ++k) {
                float3 sp = p + sunDir * (shStep * float(k));
                float shRel = hRel + (sunDir.y * shStep * float(k)) / max(hTop - hBase, 1.0);
                sunTau += sampleCloudDensity(sp, shRel, bandCover, uCloud.bandLow.w, uCloud.bandMid.w, uCloud.eyeWorldAndTime.w, isCirrus) * shStep;
            }
            float directAtten = exp(-sunTau * 1.15) * 0.72 + exp(-sunTau * 0.28) * 0.28;
            float powder = 1.0 - 0.45 * exp(-dens * dt * 2.2);
            float heightAmb = lerp(0.55, 1.08, hRel);

            float3 stepRad = directCol * (directAtten * powder * phase * earthLit) + ambCol * heightAmb;
            // Fade distant clouds naturally into aerial horizon color.
            float farFade = smoothstep(135000.0, 22000.0, t);
            float stepExt = dens * dt * farFade;
            float stepTrans = exp(-stepExt);
            float3 airRad = airFade(uSky, stepRad, dir, min(t, 95000.0));

            totalLight += totalTrans * airRad * (1.0 - stepTrans);
            totalTrans *= stepTrans;
        }
    }

    return float4(totalLight, saturate(totalTrans));
}
