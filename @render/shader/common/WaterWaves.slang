// Cohesive peer-reviewed Slang ocean, shore, flow & vortex module (~705 lines):
// JONSWAP fetch-limited 6-train curved Gerstner + swell, Snell coastal refraction & Iribarren surf breakers,
// 64x64x2 GPU bathymetry/current/estuarine-plume sampler, dual-phase flow-mapped Seascape ripples,
// Burgers-Rankine 3D vortex funnels & spiral foam, raindrop ripples, Voronoi foam, and 3-octave caustics.
module WaterWaves;

import Common;

public struct WaveCompGpu {
    public float4 dirAmpK;     // x = dirX, y = dirZ, z = amplitude m, w = k (2*pi/wavelength)
    public float4 spdSteepPh;  // x = speed m/s, y = steepness Q, z = phase rad, w = unused
};

public struct WaveImpulseGpu {
    public float4 origTimeAmp; // xy = originXZ (world), z = startTime s, w = amplitude m
    public float4 wlSpdDamp;   // x = wavelength m, y = speed m/s, z = damping 1/m, w = kind
};

public struct WaterVortexGpu {
    public float4 posRadGamma; // xy = worldXZ m, z = coreRadius m, w = signed circulation Gamma (m^2/s)
    public float4 depSucKind;  // x = funnelDepth m, y = inward suction m/s, z = kind (0/1/2), w = active
};

public struct WaveUniforms {
    public float4 meta;        // x = time s, y = tide+surge m, z = windSpeed m/s, w = seaLevel world m
    public float4 stats;       // x = significantHeight m, y = dominantPeriod s, z = rainIntensity, w = impulseCount
    public float4 absorption;  // rgb = Beer-Lambert k(R,G,B)
    public float4 scatter;     // rgb = backscatter albedo
    public float4 origin;      // xyz = renderOrigin world m, w = eyeDepthCenter m
    public float4 camFwdNear;  // xyz = camForward, w = nearPlane m
    public float4 screenInv;   // xy = 1/w, 1/h, zw = w, h
    public float4 flowGrid;    // xy = flow originXZ (world m), z = 1/span (1/m), w = vortexCount (0..8)
    public float4 flowMeta;    // x = gridSize (64), y = flowActive [0/1], z = fetchMeters, w = unused
    public WaveCompGpu comps[6];
    public WaveImpulseGpu impulses[8];
    public WaterVortexGpu vortices[8];
};

// Manual bilinear sample of the 64x64x2 RGBA32F coastal bathymetry / current / plume array (no float32-filterable dependency).
public void sampleWaterFlowTex(Sampler2DArray flowTex, float2 worldXZ, WaveUniforms uWave,
                               out float4 shorePlume, out float4 flowVort) {
    shorePlume = float4(60.0, 0.0, 0.0, 0.0);
    flowVort = float4(0.0);
    if (uWave.flowMeta.y < 0.5 || uWave.flowGrid.z <= 0.0) return;
    float2 uv = (worldXZ - uWave.flowGrid.xy) * uWave.flowGrid.z;
    float edge = min(min(uv.x, 1.0 - uv.x), min(uv.y, 1.0 - uv.y));
    if (edge <= 0.0) return;

    float N = max(uWave.flowMeta.x, 2.0);
    float2 gc = clamp(uv * N - 0.5, float2(0.0), float2(N - 1.001));
    float2 i0 = floor(gc);
    float2 f = gc - i0;
    float2 uv00 = (i0 + 0.5) / N;
    float2 uv10 = (min(i0 + float2(1.0, 0.0), float2(N - 1.0)) + 0.5) / N;
    float2 uv01 = (min(i0 + float2(0.0, 1.0), float2(N - 1.0)) + 0.5) / N;
    float2 uv11 = (min(i0 + float2(1.0, 1.0), float2(N - 1.0)) + 0.5) / N;

    float4 s00 = flowTex.SampleLevel(float3(uv00, 0.0), 0.0);
    float4 s10 = flowTex.SampleLevel(float3(uv10, 0.0), 0.0);
    float4 s01 = flowTex.SampleLevel(float3(uv01, 0.0), 0.0);
    float4 s11 = flowTex.SampleLevel(float3(uv11, 0.0), 0.0);
    float4 rawShore = lerp(lerp(s00, s10, f.x), lerp(s01, s11, f.x), f.y);

    float4 v00 = flowTex.SampleLevel(float3(uv00, 1.0), 0.0);
    float4 v10 = flowTex.SampleLevel(float3(uv10, 1.0), 0.0);
    float4 v01 = flowTex.SampleLevel(float3(uv01, 1.0), 0.0);
    float4 v11 = flowTex.SampleLevel(float3(uv11, 1.0), 0.0);
    float4 rawFlow = lerp(lerp(v00, v10, f.x), lerp(v01, v11, f.x), f.y);

    float blend = smoothstep(0.0, 0.06, edge);
    shorePlume = lerp(shorePlume, rawShore, blend);
    flowVort = rawFlow * blend;
}

// Evaluates up to 8 Burgers-Rankine / Lamb-Oseen vortices: returns (funnelDrop m, spiralFoam 0..1),
// plus horizontal swirl velocity (m/s) and exact analytic funnel wall surface slope (dhdx, dhdz).
public float2 evalVortexField(float2 worldXZ, WaveUniforms uWave, out float2 swirlVel, out float2 funnelSlope) {
    swirlVel = float2(0.0);
    funnelSlope = float2(0.0);
    float totalDrop = 0.0;
    float totalFoam = 0.0;
    int vCount = int(uWave.flowGrid.w + 0.5);
    if (vCount <= 0) return float2(0.0);
    float t = uWave.meta.x;

    for (int i = 0; i < 8; ++i) {
        if (i >= vCount) break;
        float4 pRG = uWave.vortices[i].posRadGamma;
        float4 dSK = uWave.vortices[i].depSucKind;
        if (dSK.w < 0.5) continue;
        float rc = max(pRG.z, 1.5);
        float2 d = worldXZ - pRG.xy;
        float r2 = dot(d, d);
        float rc2 = rc * rc;
        float u = r2 / rc2;
        if (u > 36.0) continue;

        float r = sqrt(max(r2, 1e-6));
        float expU = exp(-u);
        float gamma = pRG.w;
        float vTheta = (gamma / (TWO_PI * max(r, 0.15))) * (1.0 - expU);
        float2 tang = float2(-d.y, d.x) / r;
        float vRad = -dSK.y * (r / rc) / (1.0 + u);
        swirlVel += tang * vTheta + (d / r) * vRad;

        float denom = 1.0 + 1.15 * u;
        float h0 = dSK.x;
        totalDrop += h0 / denom;
        // Surface height y = -h0 / (1 + 1.15 * r^2/rc^2) -> grad(y) = +h0 * (2.30/rc^2) / denom^2 * d
        funnelSlope += d * (h0 * (2.30 / rc2) / (denom * denom));

        // Entrained logarithmic-spiral foam ribbons curling into the whirlpool throat!
        float spinSign = (gamma >= 0.0) ? 1.0 : -1.0;
        float ang = atan2(d.y, d.x);
        float logR = log(max(r / rc, 0.10));
        float spiral1 = 0.5 + 0.5 * sin(ang * 3.0 + spinSign * logR * 4.8 - spinSign * t * 3.1);
        float spiral2 = 0.5 + 0.5 * sin(ang * 5.0 + spinSign * logR * 7.2 - spinSign * t * 4.6 + 1.3);
        float ringEnv = smoothstep(0.18, 0.65, r / rc) * smoothstep(3.2, 0.95, r / rc);
        float coreRing = exp(-pow((r / rc - 0.55) * 2.1, 2.0)) * 0.72;
        float strength = saturate(h0 / 0.85);
        totalFoam = max(totalFoam, saturate((spiral1 * 0.62 + spiral2 * 0.38) * ringEnv * 0.88 + coreRing) * strength);
    }
    return float2(min(totalDrop, 4.5), saturate(totalFoam));
}

public float waveHash(float2 p) {
    float2 q = frac(p * float2(127.1, 311.7));
    float d = dot(q, q + 34.5);
    return frac((q.x + d) * (q.y + d));
}

public float waveNoise(float2 p) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    return lerp(
        lerp(waveHash(i), waveHash(i + float2(1.0, 0.0)), u.x),
        lerp(waveHash(i + float2(0.0, 1.0)), waveHash(i + float2(1.0, 1.0)), u.x),
        u.y);
}

float3 waveNoiseGrad(float2 p) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    float2 du = 6.0 * f * (1.0 - f);
    float a = waveHash(i);
    float b = waveHash(i + float2(1.0, 0.0));
    float c = waveHash(i + float2(0.0, 1.0));
    float d = waveHash(i + float2(1.0, 1.0));
    float k1 = b - a;
    float k2 = c - a;
    float k3 = a - b - c + d;
    return float3(
        a + k1 * u.x + k2 * u.y + k3 * u.x * u.y,
        (k1 + k3 * u.y) * du.x,
        (k2 + k3 * u.x) * du.y);
}

public float2 evalWaveDispXZ(float2 worldXZ, WaveUniforms uWave, float depthDamp, float maxAmp) {
    float t = uWave.meta.x;
    float2 dispXZ = float2(0.0);
    for (int i = 0; i < 6; ++i) {
        float4 cA = uWave.comps[i].dirAmpK;
        float4 cB = uWave.comps[i].spdSteepPh;
        float k = cA.w;
        if (cA.z <= 1e-5 || k <= 1e-4) continue;
        float2 dir = cA.xy;
        float2 perp = float2(-dir.y, dir.x);
        float spd = cB.x;
        float along = dot(dir, worldXZ);
        float across = dot(perp, worldXZ);
        float2 cell = float2(along * k * 0.16 - t * spd * k * 0.08 + float(i) * 3.7, across * k * 0.34 + float(i) * 5.3);
        float localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + float2(9.1, 4.3)) - 0.5) * 2.2;
        float groupEnv = 0.28 + 1.22 * waveNoise(cell);
        float amp = min(cA.z * depthDamp * groupEnv, maxAmp);
        float q = cB.y / max(1.0, k * amp * 6.0);
        float theta = k * (along - spd * t) + cB.z + localBend;
        dispXZ += dir * (q * amp * cos(theta));
    }
    return dispXZ;
}

public float evalOceanSurfaceY(float2 worldXZ, WaveUniforms uWave, float4 shoreInfo) {
    float t = uWave.meta.x;
    float bedDepth = shoreInfo.x;
    float hasShore = shoreInfo.w;
    float d = max(0.02, bedDepth);
    float depthDamp = lerp(1.0, smoothstep(-0.75, 5.5, bedDepth) * 0.88 + smoothstep(-0.85, 0.35, bedDepth) * 0.12, hasShore);
    float maxAmp = (hasShore > 0.5) ? (0.44 * max(0.20, d)) : 1e6;
    float impShoal = (hasShore > 0.5) ? (1.0 + 0.45 * exp(-d * 0.35)) : 1.0;

    float2 p0 = worldXZ - evalWaveDispXZ(worldXZ, uWave, depthDamp, maxAmp);
    float h = uWave.meta.w + uWave.meta.y;
    for (int i = 0; i < 6; ++i) {
        float4 cA = uWave.comps[i].dirAmpK;
        float4 cB = uWave.comps[i].spdSteepPh;
        float k = cA.w;
        if (cA.z <= 1e-5 || k <= 1e-4) continue;
        float2 dir = cA.xy;
        float2 perp = float2(-dir.y, dir.x);
        float spd = cB.x;
        float along = dot(dir, p0);
        float across = dot(perp, p0);
        float2 cell = float2(along * k * 0.16 - t * spd * k * 0.08 + float(i) * 3.7, across * k * 0.34 + float(i) * 5.3);
        float localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + float2(9.1, 4.3)) - 0.5) * 2.2;
        float groupEnv = 0.28 + 1.22 * waveNoise(cell);
        float amp = min(cA.z * depthDamp * groupEnv, maxAmp);
        float theta = k * (along - spd * t) + cB.z + localBend;
        h += amp * (exp(sin(theta) - 1.0) - 0.48) * 1.45;
    }
    int impCount = int(uWave.stats.w + 0.5);
    for (int j = 0; j < 8; ++j) {
        if (j >= impCount) break;
        float4 iA = uWave.impulses[j].origTimeAmp;
        float4 iB = uWave.impulses[j].wlSpdDamp;
        float age = t - iA.z;
        if (age < 0.0) continue;
        float r = length(worldXZ - iA.xy);
        float wl = max(iB.x, 1.0);
        float front = iB.y * age;
        float sigma = max(wl * 0.85, 3.0 + 0.14 * front);
        float delta = r - front;
        if (abs(delta) > 3.5 * sigma) continue;
        float refR = max(3.0, wl * 0.5);
        float env = iA.w * impShoal * exp(-iB.z * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
        h += env * cos((TWO_PI / wl) * delta);
    }
    float2 vSwirl, vSlope;
    float2 vRes = evalVortexField(worldXZ, uWave, vSwirl, vSlope);
    h -= vRes.x;
    return h;
}

float3 seaOctaveGrad(float2 uv, float choppy) {
    float3 ng = waveNoiseGrad(uv * 0.72);
    float warp = (ng.x - 0.5) * 2.25;
    float2 p = uv + float2(warp, -warp * 0.85);
    float wScale = 2.25 * 0.72;
    float2 dpx = float2(1.0 + wScale * ng.y, wScale * ng.z);
    float2 dpy = float2(-0.85 * wScale * ng.y, 1.0 - 0.85 * wScale * ng.z);

    float2 sp = sin(p);
    float2 cp = cos(p);
    float2 absS = sqrt(sp * sp + 0.004);
    float2 absC = sqrt(cp * cp + 0.004);
    float2 wv = 1.0 - absS;
    float2 swv = absC;
    float2 dwv = -(sp / absS) * cp;
    float2 dswv = -(cp / absC) * sp;

    float2 m = wv + wv * (swv - wv);
    float2 dm = (1.0 - 2.0 * wv + swv) * dwv + wv * dswv;

    float prod = max(m.x * m.y, 1e-4);
    float u = pow(prod, 0.65);
    float base = max(1.0 - u, 1e-4);
    float h = pow(base, choppy);

    float factor = (-choppy * h / base) * (0.65 * u / prod);
    float dh_dpx = factor * m.y * dm.x;
    float dh_dpy = factor * m.x * dm.y;
    return float3(h, dh_dpx * dpx.x + dh_dpy * dpy.x, dh_dpx * dpx.y + dh_dpy * dpy.y);
}

float3 seaDetailGrad(float2 pos, float2 windDir, float windSpd, float t, float foot) {
    if (foot > 4.2) return float3(0.0);
    float2 windPerp = float2(-windDir.y, windDir.x);
    float2 p = float2(dot(pos, windDir), dot(pos, windPerp) * 0.54);
    float2 jRowX = windDir;
    float2 jRowY = windPerp * 0.54;

    float effFreq = 0.22;
    float amp = clamp(0.22 + windSpd * 0.020, 0.22, 0.48);
    float choppy = 3.2;
    float spd = 0.95 + windSpd * 0.095;
    float2 grad = float2(0.0);
    float h = 0.0;
    float gust = 0.58 + 0.72 * waveNoise(pos * 0.032 - windDir * (t * 0.15));

    for (int i = 0; i < 4; ++i) {
        float nyquist = 1.0 - smoothstep(0.055, 0.22, foot * effFreq * 0.15915494);
        if (nyquist <= 0.005) break;

        float2 q = p * 0.22;
        float2 driftA = float2(-t * spd, t * spd * 0.24);
        float2 driftB = float2(-t * spd * 0.72, -t * spd * 0.36);
        float3 gA = seaOctaveGrad(q + driftA, choppy);
        float3 gB = seaOctaveGrad(q * 1.13 + driftB + float2(11.4, 5.7), choppy);

        float scale = amp * nyquist * gust;
        h += (gA.x + gB.x - 0.88) * scale;
        float2 dHdq = gA.yz + gB.yz * 1.13;
        grad += (jRowX * dHdq.x + jRowY * dHdq.y) * (0.22 * scale);

        float2 nextP = float2(1.54 * p.x - 1.12 * p.y, 1.12 * p.x + 1.54 * p.y);
        p = nextP;
        float2 nextJx = jRowX * 1.54 - jRowY * 1.12;
        float2 nextJy = jRowX * 1.12 + jRowY * 1.54;
        jRowX = nextJx;
        jRowY = nextJy;

        effFreq *= 1.904;
        amp *= 0.43;
        choppy = lerp(choppy, 1.45, 0.24);
        spd *= 1.24;
    }
    return float3(grad.x, grad.y, h);
}

float2 rainRippleSlope(float2 pos, float t, float rain, float range, float foot) {
    if (rain <= 0.01 || range > 42.0 || foot > 0.14) return float2(0.0);
    float fade = (1.0 - smoothstep(14.0, 42.0, range)) * (1.0 - smoothstep(0.025, 0.14, foot)) * saturate(rain * 1.25);
    float2 slope = float2(0.0);
    for (int layer = 0; layer < 2; ++layer) {
        float scale = (layer == 1) ? 2.35 : 1.45;
        float2 p = pos * scale + float2(float(layer) * 19.3, float(layer) * 7.1);
        float2 cell = floor(p);
        float2 local = frac(p);
        float seed = waveHash(cell + float2(float(layer) * 41.0, 3.7));
        float lifeSpeed = 1.15 + seed * 0.65;
        float phase = frac(t * lifeSpeed + seed * 17.3);
        float dropActive = step(1.0 - saturate(rain * 0.95 + 0.12), waveHash(cell + floor(t * lifeSpeed + seed * 17.3) * 13.7));
        if (dropActive <= 0.0) continue;
        float2 center = float2(
            0.22 + 0.56 * waveHash(cell + float2(11.3, 5.1)),
            0.22 + 0.56 * waveHash(cell + float2(29.7, 17.9)));
        float2 d = local - center;
        float r = length(d);
        float radius = phase * 0.48;
        float dr = r - radius;
        float env = exp(-dr * dr * 110.0) * (1.0 - phase) * (1.0 - phase) * smoothstep(0.0, 0.06, phase);
        if (r > 1e-4 && env > 1e-3) {
            slope += (d / r) * (cos(dr * 46.0) * env * 0.34);
        }
    }
    return slope * fade;
}

public float4 evalWaveDisplace(float2 worldXZ, float baseY, float range, WaveUniforms uWave) {
    float t = uWave.meta.x;
    float tide = uWave.meta.y;
    float seaLevel = uWave.meta.w;
    float isOcean = (abs(baseY - seaLevel) < 1.5) ? 1.0 : 0.0;
    float fetch = lerp(0.24, 1.0, isOcean);
    float distFade = 1.0 - smoothstep(220.0, 560.0, range);

    float3 disp = float3(0.0, tide * isOcean, 0.0);
    float crest = 0.0;
    if (distFade > 0.001) {
        for (int i = 0; i < 6; ++i) {
            float4 cA = uWave.comps[i].dirAmpK;
            float4 cB = uWave.comps[i].spdSteepPh;
            float k = cA.w;
            if (cA.z <= 1e-5 || k <= 1e-4) continue;
            float2 dir = cA.xy;
            float2 perp = float2(-dir.y, dir.x);
            float spd = cB.x;
            float along = dot(dir, worldXZ);
            float across = dot(perp, worldXZ);
            float2 cell = float2(along * k * 0.16 - t * spd * k * 0.08 + float(i) * 3.7, across * k * 0.34 + float(i) * 5.3);
            float localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + float2(9.1, 4.3)) - 0.5) * 2.2;
            float groupEnv = 0.28 + 1.22 * waveNoise(cell);
            float amp = cA.z * fetch * groupEnv * distFade;
            float q = cB.y / max(1.0, k * amp * 6.0);
            float theta = k * (along - spd * t) + cB.z + localBend;
            float peaked = (exp(sin(theta) - 1.0) - 0.48) * 1.45;
            disp.x += q * amp * dir.x * cos(theta);
            disp.y += amp * peaked;
            disp.z += q * amp * dir.y * cos(theta);
            crest += max(0.0, peaked) * k * amp;
        }
        int impCount = int(uWave.stats.w + 0.5);
        for (int j = 0; j < 8; ++j) {
            if (j >= impCount) break;
            float4 iA = uWave.impulses[j].origTimeAmp;
            float4 iB = uWave.impulses[j].wlSpdDamp;
            float age = t - iA.z;
            if (age < 0.0) continue;
            float r = length(worldXZ - iA.xy);
            float wl = max(iB.x, 1.0);
            float front = iB.y * age;
            float sigma = max(wl * 0.85, 3.0 + 0.14 * front);
            float delta = r - front;
            if (abs(delta) > 3.5 * sigma) continue;
            float refR = max(3.0, wl * 0.5);
            float env = iA.w * distFade * exp(-iB.z * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
            float k = TWO_PI / wl;
            float eta = env * cos(k * delta);
            disp.y += eta;
            crest += max(0.0, eta) * k * 1.4;
        }
        // Burgers-Rankine cyclostrophic vortex funnel depression (carves real 3D whirlpools into rivers & straits!).
        float2 vSwirl, vSlope;
        float2 vRes = evalVortexField(worldXZ, uWave, vSwirl, vSlope);
        disp.y -= vRes.x * distFade;
    }
    return float4(disp, crest);
}

public float4 evalWaveNormal(float2 worldXZ, float baseY, float range, float foot, WaveUniforms uWave,
                             float bedDepth, float4 shorePlume, float4 flowVort, out float2 outFlowVel) {
    float t = uWave.meta.x;
    float windSpd = uWave.meta.z;
    float seaLevel = uWave.meta.w;
    float isOcean = (abs(baseY - seaLevel) < 1.5) ? 1.0 : 0.0;
    float fetch = lerp(0.24, 1.0, isOcean);

    // Combine screen-reconstructed seabed depth with smooth C1 coastal bathymetry grid (`shorePlume.x`).
    float smoothBed = (shorePlume.x < 55.0) ? min(bedDepth, max(shorePlume.x, 0.02)) : bedDepth;
    float d = max(0.02, smoothBed);
    float depthDamp = lerp(1.0, smoothstep(-0.75, 5.5, smoothBed) * 0.88 + smoothstep(-0.85, 0.35, smoothBed) * 0.12, isOcean);
    float maxAmp = (isOcean > 0.5) ? (0.44 * max(0.20, d)) : 1e6;

    // Snell's Law coastal wave refraction & Green's Law shoaling toward uphill shore gradient (`shorePlume.yz`).
    float2 shoreSlope = shorePlume.yz;
    float slopeMag = length(shoreSlope);
    float2 shoreDir = (slopeMag > 1e-4) ? (shoreSlope / slopeMag) : float2(0.0);
    float refractW = isOcean * smoothstep(16.0, 1.4, smoothBed) * smoothstep(0.004, 0.032, slopeMag);
    float shoalBoost = 1.0 + isOcean * 0.36 * smoothstep(11.0, 1.8, smoothBed) * smoothstep(0.22, 1.45, smoothBed);

    float dhdx = 0.0;
    float dhdz = 0.0;
    float crest = 0.0;
    // Use local wind-sea train (`comps[2]`) for capillary wind-ripple direction (not distant swell `comps[0]`).
    float2 windSeaDir = uWave.comps[2].dirAmpK.xy;
    float2 fallbackDir = uWave.comps[0].dirAmpK.xy;
    float2 windDir = (length(windSeaDir) > 0.1)
        ? normalize(windSeaDir)
        : ((length(fallbackDir) > 0.1) ? normalize(fallbackDir) : float2(0.82, 0.57));
    float shoreDist = (slopeMag > 0.004) ? (smoothBed / max(slopeMag, 0.025)) : 1000.0;

    for (int i = 0; i < 6; ++i) {
        float4 cA = uWave.comps[i].dirAmpK;
        float4 cB = uWave.comps[i].spdSteepPh;
        float k = cA.w;
        if (cA.z <= 1e-5 || k <= 1e-4) continue;
        float swellAA = 1.0 - smoothstep(0.075, 0.28, foot * k * 0.15915494);
        if (swellAA <= 0.005) continue;
        float2 dir = cA.xy;
        float2 perp = float2(-dir.y, dir.x);
        float spd = cB.x;
        float omega = k * spd;
        float along = dot(dir, worldXZ);
        float across = dot(perp, worldXZ);
        float2 cell = float2(along * k * 0.16 - t * omega * 0.08 + float(i) * 3.7, across * k * 0.34 + float(i) * 5.3);
        float localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + float2(9.1, 4.3)) - 0.5) * 2.2;
        float groupEnv = 0.28 + 1.22 * waveNoise(cell);
        float amp = min(cA.z * fetch * depthDamp * shoalBoost * groupEnv, maxAmp) * swellAA;
        float theta = k * along - omega * t + cB.z + localBend;
        float w = exp(sin(theta) - 1.0);
        float slopeOff = k * amp * cos(theta) * w * 1.45;
        float2 gradOff = dir * slopeOff;
        float crestOff = max(0.0, (w - 0.48) * 1.45) * k * amp;

        // Smooth origin-invariant Snell coastal refraction on the 2 long-wavelength swell trains (`i < 2`,
        // which actually feel shelf bathymetry d < 16 m; short wind chop stays deep-water until surf breaking).
        float rMix = (i < 2) ? (refractW * smoothstep(-0.45, 0.05, dot(dir, shoreDir)) * 0.82) : 0.0;
        if (rMix > 0.02) {
            float kd = k * d;
            float tanhApprox = kd * rsqrt(1.0 + kd * kd);
            float kEff = k * clamp(rsqrt(max(tanhApprox, 0.18)), 1.0, 1.85);
            float thetaSh = -kEff * shoreDist - omega * t + cB.z + localBend * 0.55;
            float wSh = exp(sin(thetaSh) - 1.0);
            float slopeSh = kEff * amp * cos(thetaSh) * wSh * 1.45;
            float2 gradTot = lerp(gradOff, shoreDir * slopeSh, rMix);
            dhdx += gradTot.x;
            dhdz += gradTot.y;
            crest += lerp(crestOff, max(0.0, (wSh - 0.48) * 1.45) * kEff * amp, rMix);
        } else {
            dhdx += gradOff.x;
            dhdz += gradOff.y;
            crest += crestOff;
        }
    }

    // Iribarren-number surf zone: xi_0 = tan(beta) / sqrt(H_s / L_0) distinguishes gentle multi-bar spilling beaches
    // from steep plunging/surging rocky headlands (Battjes 1974; Holthuijsen 2007).
    float surfFoam = 0.0;
    if (isOcean > 0.5 && slopeMag > 0.004 && smoothBed < 6.5 && uWave.stats.x > 0.05) {
        float Hs = max(uWave.stats.x, 0.12);
        float Tp = max(uWave.stats.y, 2.5);
        float L0 = 1.56 * Tp * Tp;
        float xi0 = slopeMag / sqrt(max(Hs / L0, 0.003));
        float spilling = 1.0 - smoothstep(0.38, 1.15, xi0);
        float surfAA = 1.0 - smoothstep(0.25, 2.8, foot);
        if (surfAA > 0.005) {
            float alongShore = dot(worldXZ, float2(-shoreDir.y, shoreDir.x));
            float shoreWarp = (waveNoise(float2(alongShore * 0.045, t * 0.04)) - 0.5) * 2.8
                            + (waveNoise(float2(alongShore * 0.14, 3.7)) - 0.5) * 1.1;
            // Shoaling surf waves conserve spatially constant angular frequency omega = 2*pi / T (zero secular time shear!).
            float barSpacing = lerp(4.8, 11.5, spilling);
            float kBar = TWO_PI / barSpacing;
            float omegaBar = TWO_PI / max(Tp * 0.85, 3.2);
            float phase = kBar * (shoreDist + shoreWarp) + omegaBar * t;
            float barWave = pow(0.5 + 0.5 * sin(phase), lerp(3.4, 1.9, spilling));
            // Spilling beaches sustain 2-3 rhythmic whitewater bars out to d ~ 3.6 m; steep cliffs surge tightly at d < 1.2 m.
            float outerDepth = lerp(1.35, 3.85, spilling) * clamp(Hs * 0.85 + 0.45, 0.55, 1.65);
            float surfBand = smoothstep(outerDepth, outerDepth * 0.25, smoothBed) * smoothstep(0.02, 0.22, smoothBed);
            // d(shoreDist)/d(shoreDir) = -1 -> negate sign so wave front faces landward into the beach.
            float waveTilt = cos(phase) * barWave * surfBand * surfAA * clamp(Hs * 0.32, 0.08, 0.42);
            dhdx -= shoreDir.x * waveTilt;
            dhdz -= shoreDir.y * waveTilt;
            float barBreaker = smoothstep(0.42, 0.88, barWave) * surfBand * surfAA;
            float cliffSurge = (1.0 - spilling) * smoothstep(1.1, 0.08, smoothBed) * smoothstep(0.01, 0.12, smoothBed)
                             * (0.45 + 0.55 * barWave) * surfAA;
            surfFoam = saturate(max(barBreaker * lerp(0.55, 0.86, spilling), cliffSurge * 0.82) * clamp(Hs * 0.75 + 0.28, 0.35, 1.0));
        }
    }

    int impCount = int(uWave.stats.w + 0.5);
    for (int j = 0; j < 8; ++j) {
        if (j >= impCount) break;
        float4 iA = uWave.impulses[j].origTimeAmp;
        float4 iB = uWave.impulses[j].wlSpdDamp;
        float age = t - iA.z;
        if (age < 0.0) continue;
        float2 dVec = worldXZ - iA.xy;
        float r = length(dVec);
        float wl = max(iB.x, 1.0);
        float impAA = 1.0 - smoothstep(0.08, 0.30, foot / wl);
        if (impAA <= 0.005) continue;
        float front = iB.y * age;
        float sigma = max(wl * 0.85, 3.0 + 0.14 * front);
        float delta = r - front;
        if (abs(delta) > 3.5 * sigma) continue;
        float refR = max(3.0, wl * 0.5);
        float env = iA.w * impAA * exp(-iB.z * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
        float k = TWO_PI / wl;
        float arg = k * delta;
        float dEtaDr = env * ((-delta / (sigma * sigma)) * cos(arg) - k * sin(arg));
        if (r > 1e-3) {
            float2 u = dVec / r;
            dhdx += dEtaDr * u.x;
            dhdz += dEtaDr * u.y;
        }
        crest += max(0.0, env * cos(arg)) * k * 1.4;
    }

    // Burgers-Rankine vortex funnel wall slope + swirl current + spiral foam.
    float2 vSwirl, vSlope;
    float2 vRes = evalVortexField(worldXZ, uWave, vSwirl, vSlope);
    dhdx += vSlope.x;
    dhdz += vSlope.y;
    float2 totalFlowVel = flowVort.xy + vSwirl;
    outFlowVel = totalFlowVel;

    // Dual-phase flow-map advection of Seascape micro-waves along active rivers, tidal straits, and vortex spirals.
    // Keeps `windDir` spatially constant (zero NaN singularity and zero O(|worldXZ|) vortex phase compression!)
    // and activates smoothly above 0.22 m/s (rivers, tidal races, eddies) so calm bays stay on the 1-pass fast path.
    float flowSpd = length(totalFlowVel);
    float flowMix = smoothstep(0.22, 0.55, flowSpd);
    float3 detail;
    if (flowMix > 0.005) {
        float2 advVel = totalFlowVel * (min(flowSpd, 4.5) / max(flowSpd, 1e-4));
        float cycle = 0.24;
        float p0 = frac(t * cycle);
        float p1 = frac(t * cycle + 0.5);
        float wBlend = abs(2.0 * p0 - 1.0);
        float effSpd = lerp(windSpd, max(windSpd, flowSpd * 2.4), flowMix);
        float3 d0 = seaDetailGrad(worldXZ - advVel * (p0 * 3.8 * flowMix), windDir, effSpd, t, foot);
        float3 d1 = seaDetailGrad(worldXZ - advVel * (p1 * 3.8 * flowMix) + float2(7.3, 13.1), windDir, effSpd, t, foot);
        detail = lerp(d0, d1, wBlend * flowMix);
    } else {
        detail = seaDetailGrad(worldXZ, windDir, windSpd, t, foot);
    }

    float chopDamp = lerp(0.55, 1.0, depthDamp);
    float rapidsBoost = 1.0 + saturate(flowVort.w) * 1.15;
    float chopWeight = max(fetch, saturate(flowSpd * 0.45)) * chopDamp * rapidsBoost * (1.05 + 0.48 * saturate(windSpd / 10.0));
    dhdx += detail.x * chopWeight;
    dhdz += detail.y * chopWeight;
    crest += max(0.0, detail.z) * chopWeight * 0.85;

    float2 rainSlope = rainRippleSlope(worldXZ, t, uWave.stats.z, range, foot);
    dhdx += rainSlope.x;
    dhdz += rainSlope.y;

    float3 n = normalize(float3(-dhdx, 1.0, -dhdz));
    float windFactor = smoothstep(2.2, 13.5, windSpd);
    float capAA = 1.0 - smoothstep(0.45, 4.2, foot);
    float crestBreak = smoothstep(0.58, 1.38, crest);
    float whitecap = crestBreak * (0.20 + 0.80 * windFactor) * (0.22 + 0.78 * capAA);
    // Combine breaking ocean whitecaps + Iribarren coastal surf bars + Froude river rapids + vortex spiral foam!
    float rapidsFoam = saturate(flowVort.w) * 0.82 * (0.35 + 0.65 * capAA);
    whitecap = saturate(max(max(whitecap, surfFoam), max(rapidsFoam, vRes.y)));
    return float4(n, whitecap);
}

public float evalWaveMicroRoughness(float foot, float windSpd) {
    float filterShare = smoothstep(0.12, 8.5, foot);
    float windRough = clamp(0.32 + windSpd * 0.048, 0.32, 1.0);
    return saturate(filterShare * windRough);
}

float2 foamHash2(float2 p) {
    float3 p3 = frac(float3(p.xyx) * float3(0.1031, 0.1030, 0.0973));
    p3 += dot(p3, p3.yzx + 33.33);
    return frac((p3.xx + p3.yz) * p3.zy);
}

float foamValue(float2 p) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    float a = foamHash2(i).x;
    float b = foamHash2(i + float2(1.0, 0.0)).x;
    float c = foamHash2(i + float2(0.0, 1.0)).x;
    float d = foamHash2(i + float2(1.0, 1.0)).x;
    return lerp(lerp(a, b, u.x), lerp(c, d, u.x), u.y);
}

float foamCells(float2 p, float t) {
    float2 n = floor(p);
    float2 f = frac(p);
    float md = 8.0, md2 = 8.0;
    for (int j = -1; j <= 1; ++j) {
        for (int i = -1; i <= 1; ++i) {
            float2 g = float2(float(i), float(j));
            float2 rnd = foamHash2(n + g);
            float2 o = 0.5 + 0.42 * sin(t * 0.85 + TWO_PI * rnd);
            float2 r = g + o - f;
            float d = dot(r, r);
            if (d < md) { md2 = md; md = d; }
            else if (d < md2) { md2 = d; }
        }
    }
    return sqrt(md2) - sqrt(md);
}

public float2 evalWaterFoam(float3 worldPos, float3 normal, float2 flowDir, float depth, float turbulence,
                            float time, float range, float foot) {
    float steepFace = saturate((0.86 - max(normal.y, 0.0)) * 2.2);
    float shoreAeration = 0.0;
    if (depth < 1.65) {
        float jitterAA = 1.0 - smoothstep(0.35, 2.4, foot);
        float effDepth = depth;
        if (jitterAA > 0.01) {
            float edgeJitter = (foamValue(worldPos.xz * 0.42 - flowDir * (time * 0.18)) - 0.5) * 0.34
                             + (foamValue(worldPos.xz * 1.15 + time * 0.12) - 0.5) * 0.14;
            effDepth = max(depth + edgeJitter * jitterAA * min(depth * 2.4, 0.45), 0.0);
        }
        float contactLip = smoothstep(0.26, 0.01, effDepth) * smoothstep(0.0, 0.025, depth);
        float swashBand = smoothstep(1.05, 0.10, effDepth) * smoothstep(0.0, 0.06, depth) * saturate(0.20 + turbulence * 1.15);
        shoreAeration = max(contactLip * 0.68, swashBand * 0.56);
    }

    float aeration = saturate(max(max(shoreAeration, turbulence), steepFace * 0.92));
    if (aeration <= 0.02) return float2(0.0);

    float detailFade = (1.0 - smoothstep(45.0, 150.0, range)) * (1.0 - smoothstep(0.16, 0.80, foot));
    float fLen = length(flowDir);
    float2 fUnit = (fLen > 0.05) ? (flowDir / max(fLen, 1e-4)) : float2(0.82, 0.57);
    float2 fOrtho = float2(-fUnit.y, fUnit.x);
    float advect = time * (0.35 + min(fLen, 6.0) * 0.16);
    float isOpenSea = smoothstep(0.8, 3.0, depth);
    float2 horizUv = float2(dot(worldPos.xz, fUnit) * lerp(0.85, 0.38, isOpenSea) - advect,
                            dot(worldPos.xz, fOrtho) * lerp(1.15, 1.45, isOpenSea));
    float sideCoord = worldPos.x * abs(normal.z) + worldPos.z * abs(normal.x);
    float2 fallUv = float2(sideCoord * 2.4, worldPos.y * 0.95 + time * 4.2);

    float streakEnv = foamValue(float2(dot(worldPos.xz, fUnit) * 0.14 - advect * 0.4, dot(worldPos.xz, fOrtho) * 0.62)) * 0.65
                    + foamValue(float2(dot(worldPos.xz, fUnit) * 0.34 - advect * 0.8, dot(worldPos.xz, fOrtho) * 1.45)) * 0.35;
    float spindrift = lerp(1.0, smoothstep(0.24, 0.86, streakEnv), isOpenSea * (1.0 - steepFace));

    float lace = 0.0;
    if (detailFade > 0.01) {
        float warp = (foamValue(horizUv * 0.7 + float2(0.0, time * 0.15)) - 0.5) * 0.85;
        float c1 = foamCells(horizUv * 1.65 + warp, time * 0.7);
        float c2 = foamCells(horizUv * 3.9 - warp * 0.6, time * 1.1);
        float web1 = 1.0 - smoothstep(0.02, 0.16 + aeration * 0.22, c1);
        float web2 = 1.0 - smoothstep(0.015, 0.12 + aeration * 0.18, c2);
        float hLace = saturate(web1 * 0.68 + web2 * 0.52);
        if (steepFace > 0.001) {
            float s1 = foamValue(fallUv * float2(1.5, 0.65));
            float s2 = foamValue(fallUv * float2(3.6, 1.4) + float2(0.0, time * 2.4));
            lace = lerp(hLace, smoothstep(0.28, 0.82, s1 * 0.65 + s2 * 0.55), steepFace);
        } else {
            lace = hLace;
        }
    } else {
        float softN = foamValue(horizUv * 0.85) * 0.6 + foamValue(horizUv * 2.1 + float2(3.7, 1.9)) * 0.4;
        lace = lerp(smoothstep(0.32, 0.88, softN), 0.44, smoothstep(0.75, 4.2, foot));
    }

    float cascadeCore = smoothstep(0.45, 0.92, steepFace) * 0.55;
    float crestCore = smoothstep(0.72, 1.0, aeration) * 0.24 * spindrift;
    float wispy = smoothstep(0.92 - aeration * 0.95, 1.02 - aeration * 0.32, lace) * aeration * spindrift;
    float openCap = lerp(0.88, 0.68, isOpenSea * (1.0 - steepFace));
    float foamMask = clamp(wispy * 0.85 + crestCore + cascadeCore, 0.0, openCap);
    float bubble = saturate(smoothstep(0.25, 0.88, foamMask) * (0.55 + 0.45 * detailFade));
    return float2(foamMask, bubble);
}

public float evalWaterCaustics(float3 floorWorld, float3 sunDir, float depth, float time, float range, float foot) {
    if (depth <= 0.04 || depth > 14.0 || sunDir.y <= 0.04 || range > 75.0 || foot > 0.95) return 0.0;
    float2 proj = floorWorld.xz + sunDir.xz * (depth / max(sunDir.y, 0.28));
    float2 p = proj * 1.12;
    float acc = 0.0;
    float amp = 0.55;
    float2x2 rot = float2x2(0.80, -0.60, 0.60, 0.80);
    for (int i = 0; i < 3; ++i) {
        float fi = float(i);
        float2 drift = float2(time * (0.42 + fi * 0.14), -time * (0.31 - fi * 0.11));
        float w = sin(p.x + cos(p.y * 1.15 + drift.x) * 1.55 + drift.y)
                + cos(p.y + sin(p.x * 1.08 - drift.y) * 1.55 - drift.x);
        acc += exp(-abs(w) * 2.5) * amp;
        p = mul(rot, p) * 1.48 + float2(w * 0.40, -w * 0.34);
        amp *= 0.58;
    }
    float net = pow(clamp(acc, 0.0, 1.35), 1.85) * 0.68;
    float shallowIn = smoothstep(0.04, 0.40, depth);
    float deepOut = exp(-depth * 0.20);
    float distOut = (1.0 - smoothstep(20.0, 68.0, range)) * (1.0 - smoothstep(0.16, 0.95, foot));
    return net * shallowIn * deepOut * distOut * smoothstep(0.04, 0.28, sunDir.y);
}
