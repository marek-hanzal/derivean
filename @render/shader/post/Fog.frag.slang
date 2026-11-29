import Common;
import Atmosphere;

struct FogFragUniforms {
    float4 eyeWorldAndTime;    // xyz = world eye (m), w = elapsed time s
    float4 eyeRenderAndRadius; // xyz = render-space eye (m), w = planet radius (m)
    float4 fogParams;          // x = density (1/m), y = heightScale (m), z = baseHeight (m), w = nearPlane
    float4 weatherParams;      // x = rain [0..1], y = humidity [0..1], z = windX, w = windZ
    float4 camForward;         // xyz = camera forward unit vector, w = lightning fog flash pulse [0..1.4]
    float4 rainbowParams;      // x = gated rainbow strength [0..1] (sun-pierce behind observer * curtain), y = rainStartDistM, zw = unused
};

struct ShadowUniforms {
    float4x4 lightViewProj[4];
    float4 cascadeSplits;
    float4 shadowParams;
    float4 cloudPlace0;
    float4 cloudPlace1;
    float4 cloudBeyond; // x = sun cloud trans, y = moon cloud trans, z = aurora cloud trans, w = overhead cover
    float4 snowPlace;
    float4 snowGrid;
    float4 shoreGrid;
    float4 shoreWave;
};

[[vk::binding(0, 3)]] ConstantBuffer<FogFragUniforms> uFog : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky     : register(b1, space3);
[[vk::binding(2, 3)]] ConstantBuffer<ShadowUniforms> uShadow : register(b2, space3);

// Shared half-res linear depth (R32F, m; 1e6 for sky) matching HalfDepth.frag & Compose bilateral upsample (DREV-042).
[[vk::binding(0, 2)]] Sampler2D halfDepthTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D shadowMap0   : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D shadowMap1   : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D shadowMap2   : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D shadowMap3   : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D cloudShadow0 : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D cloudShadow1 : register(t6, space2) : register(s6, space2);

float sampleFogCascade(Sampler2D smap, float4 lightClip) {
    float3 ndc = lightClip.xyz / max(abs(lightClip.w), 1e-6);
    float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.004 || uv.x > 0.996 || uv.y < 0.004 || uv.y > 0.996 || ndc.z <= 0.0 || ndc.z >= 1.0) return 1.0;
    float d = smap.SampleLevel(uv, 0.0).r;
    return (ndc.z <= d + uShadow.shadowParams.y * 2.5) ? 1.0 : 0.0;
}

float evalFogTerrainShadow(float3 renderPos, float range) {
    if (uShadow.shadowParams.z < 0.5) return 1.0;
    float drop = horizonDropFrom(renderPos.xz, uFog.eyeRenderAndRadius.xz, uFog.eyeRenderAndRadius.w);
    float4 p4 = float4(renderPos.x, renderPos.y - drop, renderPos.z, 1.0);
    if (range < uShadow.cascadeSplits.x) return sampleFogCascade(shadowMap0, mul(uShadow.lightViewProj[0], p4));
    if (range < uShadow.cascadeSplits.y) return sampleFogCascade(shadowMap1, mul(uShadow.lightViewProj[1], p4));
    if (range < uShadow.cascadeSplits.z) return sampleFogCascade(shadowMap2, mul(uShadow.lightViewProj[2], p4));
    if (range < uShadow.cascadeSplits.w) return sampleFogCascade(shadowMap3, mul(uShadow.lightViewProj[3], p4));
    return 1.0;
}

float evalFogCloudShadow(float3 renderPos, float3 lightDir, float fallbackTrans) {
    if (lightDir.y <= 0.005 || uShadow.cloudPlace1.z <= 0.0) return fallbackTrans;
    float invY = max(lightDir.y, 0.12);
    float4 p0 = uShadow.cloudPlace0;
    float2 foot0 = renderPos.xz - lightDir.xz * ((renderPos.y - p0.w) / invY);
    float2 at0 = (foot0 - p0.xy) / max(p0.z, 1.0) + 0.5;
    float2 edge0 = min(at0, 1.0 - at0);
    float nearHeld = smoothstep(0.0, 0.06, min(edge0.x, edge0.y)) * ((p0.z > 0.0) ? 1.0 : 0.0);
    float nearLit = (nearHeld > 0.001) ? cloudShadow0.SampleLevel(at0, 0.0).r : fallbackTrans;
    float farMix = fallbackTrans;
    if (nearHeld < 0.999) {
        float4 p1 = uShadow.cloudPlace1;
        float2 foot1 = renderPos.xz - lightDir.xz * ((renderPos.y - p1.w) / invY);
        float2 at1 = (foot1 - p1.xy) / max(p1.z, 1.0) + 0.5;
        float2 edge1 = min(at1, 1.0 - at1);
        float farHeld = smoothstep(0.0, 0.06, min(edge1.x, edge1.y)) * ((p1.z > 0.0) ? 1.0 : 0.0);
        if (farHeld > 0.001) farMix = lerp(fallbackTrans, cloudShadow1.SampleLevel(at1, 0.0).r, farHeld);
    }
    return lerp(farMix, nearLit, nearHeld);
}

struct FSIn {
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

float hash3(float3 p) {
    p = frac(p * float3(0.1031, 0.1030, 0.0973));
    p += dot(p, p.yxz + 33.33);
    return frac((p.x + p.y) * p.z);
}

float vnoise(float3 p) {
    float3 i = floor(p);
    float3 f = frac(p);
    f = f * f * (3.0 - 2.0 * f);
    float a = lerp(hash3(i), hash3(i + float3(1, 0, 0)), f.x);
    float b = lerp(hash3(i + float3(0, 1, 0)), hash3(i + float3(1, 1, 0)), f.x);
    float c = lerp(hash3(i + float3(0, 0, 1)), hash3(i + float3(1, 0, 1)), f.x);
    float d = lerp(hash3(i + float3(0, 1, 1)), hash3(i + float3(1, 1, 1)), f.x);
    return lerp(lerp(a, b, f.y), lerp(c, d, f.y), f.z);
}

// Physical 42° primary & 51° secondary rainbow arc strictly gated by direct sunlight piercing behind the
// observer (`strength`) and actual nearest rain-curtain distance (`rainStartDistM`; DREV-027, Met Office).
float3 evalRainbow(float3 dir, float3 sunDir, float strength, float rainStartDistM, float sunLit, float sceneDist, float eclipseCov) {
    if (strength < 0.005 || sunLit < 0.05 || sunDir.y <= 0.01 || sunDir.y >= 0.80) return float3(0.0);
    float rStart = max(rainStartDistM, 22.0);
    float rFade = max(238.0, rStart * 0.25);
    float depthVis = smoothstep(rStart, rStart + rFade, sceneDist);
    if (depthVis <= 0.001) return float3(0.0);
    float antiCos = dot(dir, -sunDir);
    float deg = acos(clamp(antiCos, -1.0, 1.0)) * (180.0 / PI);
    float pR = exp(-pow((deg - 42.3) / 0.85, 2.0));
    float pG = exp(-pow((deg - 41.4) / 0.85, 2.0));
    float pB = exp(-pow((deg - 40.5) / 0.85, 2.0));
    float sR = exp(-pow((deg - 50.6) / 1.15, 2.0)) * 0.32;
    float sG = exp(-pow((deg - 51.7) / 1.15, 2.0)) * 0.32;
    float sB = exp(-pow((deg - 52.8) / 1.15, 2.0)) * 0.32;
    float3 bow = float3(pR + sR, pG + sG, pB + sB);
    // sunLit already carries (1 - eclipseCov) from SkyLight::sunLight; only guard strict totality (DREV-030).
    float sunCap = smoothstep(0.01, 0.08, sunDir.y) * smoothstep(0.80, 0.56, sunDir.y) * ((eclipseCov < 0.995) ? 1.0 : 0.0);
    return bow * (strength * sunLit * sunCap * depthVis * 0.16 * smoothstep(-0.05, 0.06, dir.y));
}

// Exact closed-form integral of exp(-max(0, y(t) - baseH) / hScale) over segment length dt from y0 to y1.
// Eliminates height-layer raymarch stipple noise and rim banding completely without needing jitter.
float evalHeightIntegral(float y0, float y1, float dt, float baseH, float hScale) {
    float lo = min(y0, y1);
    float hi = max(y0, y1);
    if (hi <= baseH) return dt;
    float dy = hi - lo;
    if (lo >= baseH) {
        float a = (lo - baseH) / hScale;
        float b = (hi - baseH) / hScale;
        float da = b - a;
        float avg = (da > 1e-4) ? ((exp(-a) - exp(-b)) / da) : exp(-0.5 * (a + b));
        return dt * avg;
    }
    float fBelow = (baseH - lo) / max(dy, 1e-5);
    float fAbove = (hi - baseH) / max(dy, 1e-5);
    float b = (hi - baseH) / hScale;
    float avgAbove = (b > 1e-4) ? ((1.0 - exp(-b)) / b) : exp(-0.5 * b);
    return dt * (fBelow + fAbove * avgAbove);
}

[shader("fragment")]
float4 fsMain(FSIn i) : SV_Target0 {
    if (uSky.sunDiscAndPlain.w > 0.5) return float4(0.0, 0.0, 0.0, 1.0);

    float3 dir = normalize(i.ray);
    // Read shared half-res linear depth so Fog march and Compose bilateral weights agree on every texel (DREV-042).
    float linZ = halfDepthTex.SampleLevel(i.uv, 0.0).r;
    float cosFwd = max(dot(dir, uFog.camForward.xyz), 0.1);
    float sceneDist = (linZ < 5e5) ? (linZ / cosFwd) : 60000.0;
    float maxDist = min(sceneDist, 4200.0);

    float3 sunDir = uSky.sunDirAndEclipse.xyz;
    float sunLum = dot(uSky.sunLightAndExp.rgb, float3(0.2126, 0.7152, 0.0722));
    // Rainbows require unobstructed direct Sun rays through clouds AND gated behind-observer sunlight + curtain (DREV-027).
    float sunCloudDirect = smoothstep(0.18, 0.75, uShadow.cloudBeyond.x);
    float3 rainbow = evalRainbow(dir, sunDir, uFog.rainbowParams.x, uFog.rainbowParams.y,
                                 saturate(sunLum * 0.5) * sunCloudDirect, sceneDist, uSky.sunDirAndEclipse.w);

    float baseDens = uFog.fogParams.x;
    if (baseDens <= 1e-6) {
        return float4(rainbow, 1.0);
    }

    float hScale = max(uFog.fogParams.y, 18.0);
    float baseH = uFog.fogParams.z;
    float tTime = uFog.eyeWorldAndTime.w;
    float2 wind = uFog.weatherParams.zw * (tTime * 0.35);

    // Fog only scatters light sources it can actually see (Sun, Moon, twilight, Aurora — gated by clouds & terrain!).
    float cosSun = dot(dir, sunDir);
    float g = 0.62;
    float mieSun = ((1.0 - g * g) / pow(max(0.06, 1.0 + g * g - 2.0 * g * cosSun), 1.5)) * 0.18;
    float sunDeg = asin(clamp(sunDir.y, -1.0, 1.0)) * (180.0 / PI);
    float twi = smoothstep(6.0, -1.0, sunDeg) * smoothstep(-8.0, -1.5, sunDeg);

    // Aurora fog glow requires night darkness AND per-sample clear sky above the fog (vanishes under clouds!).
    float auNight = smoothstep(0.01, -0.10, sunDir.y);
    bool auroraActive = (uSky.auroraParams.w > 0.01) && (auNight > 0.01);
    float3 auFogBase = float3(0.03, 0.24, 0.12) * (uSky.auroraParams.w * 0.35 * auNight);

    // Base diffuse sky ambient (dimmed gently under thick overcast) + cloud-gated twilight + lightning fog flash.
    float3 ambFogLight = uSky.skyAmbientAndSea.rgb * (0.36 * lerp(1.0, 0.65, saturate(uShadow.cloudBeyond.w)))
                       + float3(0.42, 0.11, 0.08) * (twi * 0.32 * lerp(0.18, 1.0, uShadow.cloudBeyond.x))
                       + float3(0.55, 0.68, 1.15) * (uFog.camForward.w * 0.45);

    // Direct Sun light + Mie forward scatter (sampled per-step against 4-cascade terrain + 2-cascade cloud shadows).
    bool sunDirectActive = (sunDir.y > -0.016) && (sunLum > 0.002);
    float3 sunFogLight = uSky.sunLightAndExp.rgb * (0.28 + mieSun * 0.85);

    // Direct Moon light + subtle lunar Mie scatter at night (shadowed per-step by cliffs & clouds!).
    float3 moonDir = uSky.moonDirAndIllum.xyz;
    float moonUmbra = uSky.moonSunwardAndUmbra.w;
    float moonPhase = pow(saturate(uSky.moonDirAndIllum.w), 1.35) * (1.0 - moonUmbra * 0.92);
    float moonAbove = smoothstep(0.0, 0.14, moonDir.y);
    float moonDarkGate = smoothstep(0.01, -0.09, sunDir.y);
    float moonStrength = moonPhase * moonAbove * moonDarkGate;
    bool moonDirectActive = (sunDir.y <= -0.02) && (moonDir.y > 0.015)
                         && (uSky.moonDirAndIllum.w > 0.04) && (moonUmbra < 0.92) && (moonStrength > 0.005);
    float3 moonFogLight = float3(0.0);
    if (moonDirectActive) {
        float cosMoon = dot(dir, moonDir);
        float mieMoon = ((1.0 - g * g) / pow(max(0.06, 1.0 + g * g - 2.0 * g * cosMoon), 1.5)) * 0.14;
        float3 moonTint = lerp(float3(0.045, 0.062, 0.095), float3(0.060, 0.018, 0.010), moonUmbra * 0.85);
        moonFogLight = moonTint * (moonStrength * (0.45 + mieMoon * 0.90));
    }

    const int STEPS = 24;
    float trans = 1.0;
    float3 inscatter = float3(0.0);

    for (int s = 0; s < STEPS; ++s) {
        if (trans < 0.02) break;
        float u0 = float(s) / float(STEPS);
        float u1 = float(s + 1) / float(STEPS);
        // Quadratic distance distribution concentrates samples near foreground valleys while reaching 4.2 km.
        float d0 = u0 * u0 * maxDist;
        float d1 = u1 * u1 * maxDist;
        float dt = d1 - d0;
        float y0 = uFog.eyeWorldAndTime.y + dir.y * d0;
        float y1 = uFog.eyeWorldAndTime.y + dir.y * d1;
        float hInt = evalHeightIntegral(y0, y1, dt, baseH, hScale);
        if (hInt < 1e-4) continue;

        // Smooth Nyquist-filtered 2-octave wisps at exact segment midpoint (zero dither grain, zero slicing).
        float dMid = 0.5 * (d0 + d1);
        float3 wp = uFog.eyeWorldAndTime.xyz + dir * dMid;
        float3 np = float3((wp.x - wind.x) * 0.0045, wp.y * 0.018, (wp.z - wind.y) * 0.0045);
        float n1 = lerp(0.5, vnoise(np), smoothstep(420.0, 140.0, dt));
        float n2Vis = smoothstep(140.0, 35.0, dt);
        float n2 = (n2Vis > 0.01) ? lerp(0.5, vnoise(np * 2.35 + float3(11.3, 4.7, 19.1)), n2Vis) : 0.5;
        float wisp = smoothstep(0.24, 0.82, n1 * 0.65 + n2 * 0.35);

        // Evaluate per-sample direct light visibility (terrain shadow + cloud shadow) at this 3D fog point!
        float3 stepLight = ambFogLight;
        float3 rp = uFog.eyeRenderAndRadius.xyz + dir * dMid;
        if (sunDirectActive) {
            float sCloud = (sunDir.y > 0.005) ? evalFogCloudShadow(rp, sunDir, uShadow.cloudBeyond.x) : uShadow.cloudBeyond.x;
            float sTerr = (sunDir.y > 0.005) ? evalFogTerrainShadow(rp, dMid) : 1.0;
            stepLight += sunFogLight * (sCloud * sTerr);
        } else {
            float mCloud = uShadow.cloudBeyond.y;
            if (moonDirectActive) {
                mCloud = evalFogCloudShadow(rp, moonDir, uShadow.cloudBeyond.y);
                float mTerr = evalFogTerrainShadow(rp, dMid);
                stepLight += moonFogLight * (mCloud * mTerr);
            }
            if (auroraActive) {
                // On moonless aurora nights `cloudShadow0/1` is projected vertically (0,1,0); on moonlit nights use local cloud map too.
                float auCloud = moonDirectActive
                    ? min(mCloud, uShadow.cloudBeyond.z)
                    : evalFogCloudShadow(rp, float3(0.0, 1.0, 0.0), uShadow.cloudBeyond.z);
                stepLight += auFogBase * smoothstep(0.20, 0.78, auCloud);
            }
        }

        float ext = baseDens * hInt * (0.35 + 1.15 * wisp);
        float stepT = exp(-ext);
        inscatter += trans * stepLight * (1.0 - stepT);
        trans *= stepT;
    }

    return float4(inscatter + rainbow * trans, saturate(trans));
}
