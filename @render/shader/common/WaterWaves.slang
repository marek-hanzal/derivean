// Cohesive surface waves, current advection, rain, foam, and caustics (382 lines).
module WaterWaves;

import Common;

public struct WaveCompGpu {
    public float4 dirAmpK;     // x = dirX, y = dirZ, z = amplitude m, w = k (2*pi/wavelength)
    public float4 speedPhase;  // x = speed m/s, y = phase rad
};

public struct WaveImpulseGpu {
    public float4 origTimeAmp; // xy = originXZ (world), z = startTime s, w = amplitude m
    public float4 wlSpdDamp;   // x = wavelength m, y = speed m/s, z = damping 1/m, w = kind
};

public struct TsunamiGpu {
    public float4 pulse;
    public float4 slowness;
};

public struct WaveUniforms {
    public float4 meta;        // x = time s, y = tide+surge m, z = windSpeed m/s, w = seaLevel world m
    public float4 stats;       // x = significantHeight m, y = dominantPeriod s, z = rainIntensity, w = impulseCount
    public float4 absorption;  // rgb = Beer-Lambert k(R,G,B), w = eyeGroundY reference (m)
    public float4 scatter;     // rgb = backscatter albedo
    public float4 freshAbsorption; // rgb = fresh k(R,G,B), w = local air temperature (C)
    public float4 freshScatter;    // rgb = fresh backscatter, w = snowpack frost cover [0..1]
    public float4 origin;      // xyz = renderOrigin world m, w = eyeDepthCenter m
    public float4 camFwdNear;  // xyz = camForward, w = nearPlane m
    public float4 screenInv;   // xy = 1/w, 1/h, zw = tan half horizontal/vertical FOV
    public float4 flowGrid;    // xy = flow originXZ (world m), z = 1/span (1/m)
    public float4 flowMeta;    // x = gridSize (64), y = flowActive [0/1], z = fetchMeters, w = local freshwaterIce [0..1]
    public WaveCompGpu comps[6];
    public WaveImpulseGpu impulses[8];
    public float4 tsunamiOrigin;
    public TsunamiGpu tsunamis[8];
    public float4 voxelWaveBox; // xy = active voxel-wave minXZ (world m), z = 1/span (1/m), w = active [0/1]
};

// Manual bilinear sampling keeps the field filterable on devices without float32 texture filtering.
float4 sampleFlowLayer(Sampler2DArray flowTex, float2 worldXZ, WaveUniforms waves, float layer, float4 fallback) {
    if (waves.flowMeta.y < 0.5 || waves.flowGrid.z <= 0.0) return fallback;
    float2 uv = (worldXZ - waves.flowGrid.xy) * waves.flowGrid.z;
    float edge = min(min(uv.x, 1.0 - uv.x), min(uv.y, 1.0 - uv.y));
    if (edge <= 0.0) return fallback;

    float n = waves.flowMeta.x;
    float2 grid = clamp(uv * n - 0.5, float2(0.0), float2(n - 1.0));
    float2 lo = floor(grid);
    float2 hi = min(lo + 1.0, float2(n - 1.0));
    float2 f = grid - lo;
    float4 a = flowTex.SampleLevel(float3((lo + 0.5) / n, layer), 0.0);
    float4 b = flowTex.SampleLevel(float3((float2(hi.x, lo.y) + 0.5) / n, layer), 0.0);
    float4 c = flowTex.SampleLevel(float3((float2(lo.x, hi.y) + 0.5) / n, layer), 0.0);
    float4 d = flowTex.SampleLevel(float3((hi + 0.5) / n, layer), 0.0);
    return lerp(fallback, lerp(lerp(a, b, f.x), lerp(c, d, f.x), f.y), smoothstep(0.0, 0.08, edge));
}

public float4 sampleWaterBed(Sampler2DArray flowTex, float2 worldXZ, WaveUniforms waves) {
    return sampleFlowLayer(flowTex, worldXZ, waves, 0.0, float4(60.0, 0.0, 0.0, 0.0));
}

public float4 sampleWaterCurrent(Sampler2DArray flowTex, float2 worldXZ, WaveUniforms waves, bool ocean) {
    return sampleFlowLayer(flowTex, worldXZ, waves, ocean ? 1.0 : 2.0, float4(0.0));
}

// Inland layer: wet coverage, wind fetch (m), bank aeration, seasonal freshwater ice cover [0..1].
public float4 sampleInlandWater(Sampler2DArray flowTex, float2 worldXZ, WaveUniforms waves) {
    return sampleFlowLayer(flowTex, worldXZ, waves, 3.0, float4(0.0));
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

// Gradient of the same smooth value noise used for foam, in lattice units.
float2 waterNoiseGradient(float2 p) {
    float2 i = floor(p);
    float2 f = frac(p);
    float2 u = f * f * (3.0 - 2.0 * f);
    float a = waveHash(i);
    float b = waveHash(i + float2(1.0, 0.0));
    float c = waveHash(i + float2(0.0, 1.0));
    float d = waveHash(i + float2(1.0, 1.0));
    return 6.0 * f * (1.0 - f) * float2(lerp(b - a, d - c, u.y), lerp(c - a, d - b, u.x));
}

public struct SurfaceWave {
    public float height; // relative to the water datum (mean sea + tide for open ocean)
    public float2 slope;
    public float foam;
};

// Local planar projection of the world-time pulse (Tsunami.cpp). Fade only the
// projection beyond its 4 km chart, independently of the short-wave geometric LOD.
public SurfaceWave sampleTsunamiSurface(float2 xz, WaveUniforms waves, float depth) {
    SurfaceWave result = {};
    if (depth <= 0.0 || waves.tsunamiOrigin.z <= 0.0) return result;
    float2 offset = xz - waves.tsunamiOrigin.xy;
    float fade = 1.0 - smoothstep(3000.0, 4000.0, length(offset));
    if (fade <= 0.0) return result;
    float envelope = 0.0;
    for (int i = 0; i < int(waves.tsunamiOrigin.z); ++i) {
        float4 pulse = waves.tsunamis[i].pulse;
        float2 slowness = waves.tsunamis[i].slowness.xy;
        float q = (pulse.x - dot(offset, slowness)) / pulse.y;
        if (q <= 0.0 || q >= 1.0) continue;
        float amp = min(pulse.z * sqrt(sqrt(pulse.w / max(depth, 0.1))), 0.44 * depth) * 1.53960072;
        float s, c, sine, cosine;
        sincos(0.5 * TWO_PI * q, s, c);
        sincos(TWO_PI * q, sine, cosine);
        float eta = -amp * sine * s * s;
        result.height += eta;
        envelope += abs(eta);
        result.slope += slowness * (amp * TWO_PI / pulse.y) * (cosine * s * s + sine * s * c);
    }
    float scale = fade * min(1.0, 0.44 * depth / max(envelope, 1e-6));
    result.height *= scale;
    result.slope *= scale;
    return result;
}

public float waveDistanceFade(float range) { return 1.0 - smoothstep(175.0, 400.0, range); }
// Fade 3D ocean vertex displacement before coarse greedy-merged far-cube LOD rings (levels 4+)
// so T-junctions never crack open, while fragment wave normals & crests carry out to 14 km.
public float oceanVertexFade(float range) { return 1.0 - smoothstep(180.0, 380.0, range); }

float waterWaveFilter(float foot, float k) {
    return 1.0 - smoothstep(0.16, 0.5, foot * k / TWO_PI);
}

// Airy carriers and the depth budget match Waves.cpp (docs/credits/coasts.md).
// The local depth is held constant when differentiating. Pixel filtering only affects displayed slopes and foam.
public SurfaceWave sampleSurfaceWave(float2 xz, WaveUniforms waves, float depth, bool ocean, float foot, float fade) {
    SurfaceWave result = {};
    if (depth <= 0.0) return result;
    SurfaceWave tsunami = {};
    if (ocean) tsunami = sampleTsunamiSurface(xz, waves, depth);
    if (fade <= 0.0) return tsunami;
    float t = waves.meta.x;
    float depthDamp = 0.88 * smoothstep(-0.75, 5.5, depth) + 0.12 * smoothstep(-0.85, 0.35, depth);
    float bound = 0.0;
    float crest = 0.0;
    float shoal = 1.0 + 0.45 * exp(-depth * 0.35);
    int count = int(waves.stats.w + 0.5);
    for (int j = 0; j < count; ++j) {
        float4 a = waves.impulses[j].origTimeAmp;
        float4 b = waves.impulses[j].wlSpdDamp;
        float age = t - a.z;
        if (age < 0.0) continue;
        float2 offset = xz - a.xy;
        float r = length(offset);
        float front = b.y * age;
        float sigma = max(b.x * 0.85, 3.0 + 0.14 * front);
        float delta = r - front;
        if (abs(delta) > 3.5 * sigma) continue;
        float r0 = max(3.0, b.x * 0.5);
        float env = a.w * shoal * exp(-b.z * r - 0.5 * (delta / sigma) * (delta / sigma)) * rsqrt(1.0 + r / r0);
        float k = TWO_PI / max(1.0, b.x);
        float arg = k * delta;
        float eta = env * cos(arg);
        float aa = waterWaveFilter(foot, k);
        float radial = eta * (-delta / (sigma * sigma) - b.z - 0.5 / (r0 + r)) - env * k * sin(arg);
        result.height += eta;
        result.slope += offset * (radial * aa / max(r, 0.001));
        bound += abs(env);
        crest += max(0.0, eta) * k * 1.4 * aa;
    }

    if (ocean) {
        for (int i = 0; i < 6; ++i) {
            float4 band = waves.comps[i].dirAmpK;
            if (band.z <= 1e-5 || band.w <= 1e-4) continue;
            float2 phase = waves.comps[i].speedPhase.xy;
            float theta = band.w * (dot(band.xy, xz) - phase.x * t) + phase.y;
            float amp = band.z * depthDamp;
            float aa = waterWaveFilter(foot, band.w);
            float eta = amp * sin(theta) * aa;
            result.height += eta;
            result.slope += band.xy * (band.w * amp * cos(theta) * aa);
            bound += amp * aa;
            crest += max(0.0, eta) * band.w;
        }
    }

    // Battjes & Janssen 1978: use one H/d limit for the summed surface, including impulses.
    float scale = min(1.0, 0.44 * depth / max(bound, 1e-6)) * fade;
    result.height *= scale;
    result.slope *= scale;
    if (ocean) {
        float swash = (1.0 - smoothstep(0.23, 1.6, depth)) * smoothstep(0.02, 0.13, depth);
        float risingCrest = smoothstep(0.02, 0.33, result.height / max(0.44 * depth, 0.02));
        float shore = swash * risingCrest * smoothstep(0.06, 0.40, waves.stats.x);
        float windCap = smoothstep(0.09, 0.25, crest * scale) * smoothstep(2.8, 11.0, waves.meta.z);
        float swellCap = smoothstep(0.11, 0.28, crest * scale) * smoothstep(0.85, 2.5, waves.stats.x) * 0.58;
        float whitecap = max(windCap, swellCap);
        result.foam = max(shore, whitecap);
    }
    result.height += tsunami.height;
    result.slope += tsunami.slope;
    return result;
}

public float evalOceanSurfaceY(float2 worldXZ, WaveUniforms waves, float4 shoreInfo) {
    float depth = shoreInfo.w > 0.5 ? shoreInfo.x : 60.0;
    return waves.meta.w + waves.meta.y + sampleSurfaceWave(worldXZ, waves, depth, true, 0.0, 1.0).height;
}

// Two local backtraces approximate advection through the sampled current (Vlachos 2010,
// docs/credits/rendering.md). Each sample has zero weight at its wrap; phase never
// uses the dot product of a spatially varying flow direction and absolute position.
struct FlowTrace {
    float2 first;
    float2 second;
    float blend;
};

FlowTrace flowTrace(float2 xz, float2 velocity, float time) {
    float speed = length(velocity);
    float2 v = velocity * min(1.0, 3.0 / max(speed, 0.001));
    float p0 = frac(time / 4.0);
    float p1 = frac(time / 4.0 + 0.5);
    FlowTrace trace;
    trace.first = xz - v * (4.0 * (p0 - 0.5));
    trace.second = xz - v * (4.0 * (p1 - 0.5));
    trace.blend = 0.5 + 0.5 * cos(TWO_PI * p0);
    return trace;
}

float2 rippleSlope(float2 p, float2 dir, float time, float foot, float slope, float k, float speed) {
    float2 q = p - dir * (speed * time);
    // Packet modulation stays in unresolved wind detail. The resolved gravity carriers
    // keep their coherent phase and exact locally constant-depth derivative.
    float2 flank = float2(-dir.y, dir.x);
    float2 packetPos = k * float2(dot(q, dir) * 0.17, dot(q, flank) * 0.49);
    float packet = waveNoise(packetPos);
    float phase = k * dot(q, dir) + (packet - 0.5) * 2.4;
    return dir * (slope * lerp(0.24, 1.35, packet) * cos(phase) * waterWaveFilter(foot, k));
}

float2 currentRippleSlope(float2 p, float foot, float scale) {
    // Aperiodic, gently elongated detail gives flow something visible to carry
    // without imprinting a globally coherent set of crests across a river.
    const float2 axis = float2(0.80, 0.60);
    const float2 across = float2(-0.60, 0.80);
    float2 u = float2(dot(p, axis), dot(p, across)) * scale;
    float2 broad = waterNoiseGradient(u * float2(1.35, 0.78));
    float2 fine = waterNoiseGradient(u * float2(3.7, 2.25) + float2(18.7, 6.4));
    return (axis * broad.x + across * broad.y * 0.58) * (1.0 - smoothstep(0.15, 0.85, foot * scale))
         + (axis * fine.x + across * fine.y * 0.61) * (0.32 * (1.0 - smoothstep(0.08, 0.40, foot * scale)));
}

public float2 waterDetailSlope(float2 xz, float2 velocity, float t, float wind, float2 windDir,
                              float foot, float depth, float inlandFetch, bool ocean, float seaHeight) {
    float2 across = float2(-windDir.y, windDir.x);
    float exposedLake = smoothstep(24.0, 144.0, inlandFetch) * smoothstep(0.2, 1.3, depth);
    float breeze = lerp(0.060 + 0.10 * exposedLake, 0.22, float(ocean)) * sqrt(saturate((wind + (ocean ? 1.2 : 0.0)) / 10.0));
    float2 slope = rippleSlope(xz, windDir, t, foot, breeze, 3.5, 1.65)
                 + rippleSlope(xz, normalize(windDir + across * 0.65), t, foot, breeze * 0.70, 5.3, 1.30)
                 + rippleSlope(xz, normalize(windDir - across * 1.05), t, foot, breeze * 0.48, 10.6, 0.96);
    if (ocean) {
        // Mesoscale & basin-scale ocean swell bands (lambda ~12, 30, 74, 150 m) with realistic cross-swell
        // directional spread survive large pixel footprints from mountain overlooks without corduroy banding.
        float oceanDrive = saturate(seaHeight / 2.0 + wind / 16.0) * smoothstep(0.25, 2.5, depth);
        if (oceanDrive > 0.01) {
            slope += rippleSlope(xz, normalize(windDir + across * 0.36), t, foot, 0.20 * oceanDrive, 0.52, 4.35)
                   + rippleSlope(xz, normalize(windDir - across * 0.54), t, foot, 0.17 * oceanDrive, 0.21, 6.85)
                   + rippleSlope(xz, normalize(windDir + across * 0.18), t, foot, 0.14 * oceanDrive, 0.085, 10.7)
                   + rippleSlope(xz, normalize(windDir - across * 0.42), t, foot, 0.10 * oceanDrive, 0.042, 15.2);
        }
    }
    // Longer waves on exposed lake surfaces retain structure at a larger footprint.
    float lakeSwell = breeze * exposedLake;
    if (lakeSwell > 0.001) {
        slope += rippleSlope(xz, windDir, t, foot, lakeSwell * 0.65, 1.35, 2.5)
               + rippleSlope(xz, normalize(windDir - across * 0.35), t, foot, lakeSwell * 0.42, 2.2, 2.0);
    }

    float speed = length(velocity);
    float currentDetail = lerp(0.21, 0.025, float(ocean)) * smoothstep(0.08, 2.0, speed);
    if (currentDetail > 0.001 && foot < 2.0) {
        FlowTrace advected = flowTrace(xz, velocity, t);
        // Blend fixed fine and broad structures with current speed. Changing local
        // speed never rescales or rotates the phase of an existing world-space lattice.
        float broaden = smoothstep(0.30, 2.4, speed);
        float2 fine = lerp(currentRippleSlope(advected.first, foot, 1.0),
                          currentRippleSlope(advected.second, foot, 1.0), advected.blend);
        float2 broad = lerp(currentRippleSlope(advected.first + 17.0, foot, 0.43),
                           currentRippleSlope(advected.second + 17.0, foot, 0.43), advected.blend);
        slope += currentDetail * lerp(fine, broad, broaden);
    }
    return slope;
}

public float2 rainRippleSlope(float2 pos, float t, float rain, float range, float foot) {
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
            slope += (d / r) * (cos(dr * 46.0) * env * 0.09);
        }
    }
    return slope * fade;
}

// Unresolved ripples broaden the reflected glint as the pixel footprint grows
// (Bruneton et al. 2010). This bounded scalar is a material approximation, not a slope covariance.
public float waterGlintRoughness(float foot, float wind) {
    return saturate(0.06 + min(wind, 20.0) * 0.02 + 0.32 * smoothstep(0.07, 1.8, foot));
}

float foamPatch(float2 p, float foot) {
    float broad = waveNoise(p * 0.66);
    float flecks = lerp(waveNoise(p * 2.3 + float2(13.0, 5.0)), 0.5, smoothstep(0.13, 0.65, foot));
    return smoothstep(0.28, 0.78, 0.70 * broad + 0.30 * flecks);
}

public float waterFoam(float3 position, float3 geomNormal, float2 velocity, float aeration, float t, float foot) {
    if (geomNormal.y < 0.5) {
        float side = position.x * abs(geomNormal.z) + position.z * abs(geomNormal.x);
        return 0.38 * foamPatch(float2(side * 1.8, position.y + 2.6 * t), foot);
    }
    if (aeration <= 0.001) return 0.0;
    FlowTrace advected = flowTrace(position.xz, velocity, t);
    float2 churn = float2(sin(t * 1.1), cos(t * 0.87)) * 0.14;
    float mask = lerp(foamPatch(advected.first + churn, foot),
                      foamPatch(advected.second + churn, foot), advected.blend);
    return aeration * (0.10 + 0.65 * mask);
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
