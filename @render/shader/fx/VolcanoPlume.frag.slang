// A fused turbulent volcanic jet, neutral-buoyancy umbrella and advected ash cloud.
// The 317-line pass keeps bounds, continuous density, and its front-to-back optical integration together.
// Visual references: Pinatubo 1991, NASA Earth Observatory Raikoke 2019, Decker 2025 (docs/credits/volcanism.md).
import Common;
import Atmosphere;
import CloudDensity;
import CloudRay;
import Volcano;

struct VolcanoPlumeUniforms {
    CloudSky sky;
    float4 eyeAndClouds;   // xyz = eye in render space; w = weather clouds active
    float4 camAndTime;    // xyz = camera forward; w = elapsed time s
    float4 flash;         // xyz = bolt in curved render space; w = flash energy
};

[[vk::binding(0, 3)]] ConstantBuffer<VolcanoPlumeUniforms> uVolc : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(0, 2)]] Sampler2DArray bandsTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D shapesTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler3D detailsTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D levelsTex : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D halfDepthTex : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D cloudsTex : register(t5, space2) : register(s5, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

static const float2 NoHit = float2(1e9, -1e9);
static const float4 Clear = float4(0.0, 0.0, 0.0, 1.0);

float2 clipRay(float2 a, float2 b) {
    float2 s = float2(max(a.x, b.x), min(a.y, b.y));
    return s.x < s.y ? s : NoHit;
}

// Closest-approach form preserves the discriminant at planetary viewing distances.
float2 raySphere(float3 o, float3 d, float radius) {
    float a = dot(d, d);
    float t = -dot(o, d) / a;
    float3 closest = o + t * d;
    float edgeSq = (radius * radius - dot(closest, closest)) / a;
    if (edgeSq <= 0.0) return NoHit;
    return t + float2(-1.0, 1.0) * sqrt(edgeSq);
}

float2 rayCylinder(float2 origin, float2 direction, float radius, float2 slab) {
    if (dot(direction, direction) < 1e-10) return dot(origin, origin) < radius * radius ? slab : NoHit;
    return clipRay(slab, raySphere(float3(origin, 0.0), float3(direction, 0.0), radius));
}

float2 rayStem(VolcanoGpu v, float3 o, float3 d) {
    float height = v.column.x;
    if (height <= 0.0 || v.column.y <= 0.001) return NoHit;
    float baseHeight = v.blast.z - 0.20 * v.vent.w;
    float2 slab = float2(-1e9, 1e9);
    if (abs(d.y) > 0.00001) {
        float t0 = (baseHeight - o.y) / d.y;
        float t1 = (height - o.y) / d.y;
        slab = float2(min(t0, t1), max(t0, t1));
    } else if (o.y < baseHeight || o.y >= height) return NoHit;

    // First enclose the complete curved column. Then tighten against the heights
    // actually crossed: the throat is only tens of metres wide, even for big caps.
    float2 shear = v.bend.xy / height;
    float bend = length(v.bend.xy);
    float radius = ventStemRadius(v, 1.0) * 1.25 + bend * 0.17;
    float2 coarse = rayCylinder(o.xz - o.y * shear, d.xz - d.y * shear, radius,
                               clipRay(slab, float2(0.5, 300000.0)));
    if (coarse.x >= coarse.y) return NoHit;
    float2 crossed = saturate((o.y + d.y * coarse) / height);
    float mid = 0.5 * (crossed.x + crossed.y);
    float delta = 0.5 * (crossed.x - crossed.y);
    shear = v.bend.xy * ((0.4 + 1.2 * mid) / height);
    float2 axis = ventSpine(v, mid) - shear * (mid * height);
    radius = ventStemRadius(v, max(crossed.x, crossed.y)) * 1.25 + bend * (0.6 * delta * delta);
    return rayCylinder(o.xz - o.y * shear - axis, d.xz - d.y * shear, radius, coarse);
}

float2 rayAsh(float4 body, float halfHeight, float tau, float2 flow, float3 eye, float3 dir) {
    if (tau <= 0.001 || body.w <= 0.0) return NoHit;
    return raySphere(ashSpace(eye - body.xyz, body.w, halfHeight, flow),
                     ashSpace(dir, body.w, halfHeight, flow), 1.21);
}

float roughDensity(float potential, float turbulence) {
    return max(0.0, potential + turbulence) * smoothstep(-0.28, 0.30, potential + turbulence);
}

float3 ashNormal(float3 p, float radius, float halfHeight) {
    return normalize(p / float3(radius * radius, halfHeight * halfHeight, radius * radius) + float3(0.0, 1e-7, 0.0));
}

// Use the same weather and cloud density as the cloud pass for the part of the sky in front of the ash.
float cloudTransBefore(float3 eye, float3 dir, float limit, float sceneDist, float cloudTrans, float sphere, VolcanoGpu v) {
    if (limit <= 1.0) return 1.0;
    float tau = 0.0;
    float frontSpan = 0.0;
    float fullSpan = 0.0;
    float inv2R = sphere > 1000.0 ? 0.5 / sphere : 0.0;
    CloudSky c = uVolc.sky;
    float eyeAltitude = eye.y + c.steerDatum.z;
    for (int band = 0; band < 3; ++band) {
        float4 range = cloudRange(c, band);
        if (range.z <= 0.0) continue;
        float2 segment = cloudRayInterval(eyeAltitude, dir.y, range.xy, sphere, min(sceneDist, 192000.0));
        if (segment.x >= segment.y) continue;
        float middle = 0.5 * (segment.x + segment.y);
        float3 pMid = eye + dir * middle;
        float4 bandShape = sampleBands(bandsTex, cloudCell(c, pMid), band * 2, c.grid.w);
        float broadSigma = bandShape.x * bandShape.w * smoothstep(182000.0, 132000.0, middle);
        fullSpan += (segment.y - segment.x) * broadSigma;
        segment.y = min(segment.y, limit);
        if (segment.x >= segment.y) continue;
        float span = segment.y - segment.x;
        frontSpan += span * broadSigma;
        int steps = int(clamp(ceil(span / max(240.0, segment.x * 0.022)), 6.0, 20.0));
        float dt = span / float(steps);
        for (int j = 0; j < steps; ++j) {
            float t = segment.x + (float(j) + 0.5) * dt;
            float3 p = eye + dir * t;
            float2 offset = p.xz - eye.xz;
            p.y += dot(offset, offset) * inv2R;
            float density = bandCloudOf(c, bandsTex, shapesTex, detailsTex, levelsTex, band, range, smallRepeat(band),
                                         cloudWind(c, band), cloudDrift(c, band), p, cloudCell(c, p),
                                         0.0, 0.0, smoothstep(18000.0, 48000.0, t)).x;
            tau += max(0.0, density) * volcanicCloudResponse(v, p) * smoothstep(182000.0, 132000.0, t) * dt;
            if (tau >= 6.0) return 0.0;
        }
    }
    // The weather march resolves pockets smaller than our foreground samples.
    // Use its measured opacity when nearly all of the weather layer is in front.
    float frontShare = smoothstep(0.69, 0.99, frontSpan / max(fullSpan, 0.0001));
    return min(exp(-tau), lerp(1.0, cloudTrans, frontShare));
}

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    VolcanoGpu v = uSky.volcano;
    float3 eye = uVolc.eyeAndClouds.xyz;
    float3 dir = normalize(input.ray);
    float sphere = uSky.skyGlowAndRadius.w;

    // Terrain and lighting use the uncurved inputs. Project each ash body's center
    // with the same horizon drop as the terrain under it.
    v.vent.y -= horizonDropFrom(v.vent.xz, eye.xz, sphere);
    v.umbrella.y -= horizonDropFrom(v.umbrella.xz, eye.xz, sphere);
    v.cloud.y -= horizonDropFrom(v.cloud.xz, eye.xz, sphere);
    float3 eyeInStem = eye - v.vent.xyz;
    float2 s = rayStem(v, eyeInStem, dir);
    float blastR = v.blast.x;
    float blastH = max(blastR * 0.28, 1.0);
    float3 blastCenter = v.vent.xyz + float3(0.0, blastH * 0.62, 0.0);
    float2 b = rayAsh(float4(blastCenter, blastR), blastH, v.blast.y, float2(0.0), eye, dir);
    s = float2(min(s.x, b.x), max(s.y, b.y));
    float2 capFlow = umbrellaFlow(v);
    float2 u = rayAsh(v.umbrella, v.optics.x, v.optics.y, capFlow, eye, dir);
    float2 a = rayAsh(v.cloud, v.optics.z, v.optics.w, v.bend.zw, eye, dir);
    if (max(s.y, max(u.y, a.y)) <= 0.0) return Clear;

    float viewZ = halfDepthTex.SampleLevel(input.uv, 0.0).r;
    float sceneDist = min(viewZ / max(dot(dir, uVolc.camAndTime.xyz), 0.06), 300000.0);
    float2 depth = float2(0.5, sceneDist);
    s = clipRay(s, depth);
    u = clipRay(u, depth);
    a = clipRay(a, depth);
    float t = min(s.x, min(u.x, a.x));
    float end = max(s.y, max(u.y, a.y));
    if (t >= end) return Clear;

    // March only intersected media. The thin stem keeps its own sampling budget
    // when the same ray also spans several kilometres of ash.
    float strideS = (s.y - s.x) / 32.0;
    float strideU = (u.y - u.x) / 25.0;
    float strideA = (a.y - a.x) / 20.0;
    float3 sun = uSky.sunDirAndEclipse.xyz;
    float3 sky = uSky.skyAmbientAndSea.rgb;
    float3 sunColor = uSky.sunLightAndExp.rgb;
    bool sunOn = sun.y > -0.16 && uSky.sunDirAndEclipse.w < 0.995;
    float phase = 0.70 + 0.36 * saturate(dot(dir, sun) * 0.5 + 0.5);
    float tNow = uVolc.camAndTime.w;
    float columnH = max(v.column.x, 1.0);
    float scale = max(max(v.vent.w * 1.8, columnH * 0.39), min(v.cloud.w, 2400.0));
    float3 origin = v.vent.w > 0.0 ? v.vent.xyz : v.cloud.xyz;
    float jetScale = max(35.0, max(v.vent.w * 5.0, blastR * 0.65));
    float baseFade = max(v.vent.w * 0.3, min(v.blast.z * 0.15, columnH * 0.045));
    float heatHeight = clamp(v.vent.w * 4.0, 8.0, max(columnH * 0.16, 8.0));
    float ventLight = min(v.column.w / max(v.vent.w * v.vent.w, 225.0), 32.0);
    float3 ventColor = lavaHue(v.column.z) * smoothstep(720.0, 1250.0, v.column.z);
    float trans = 1.0;
    float3 scattered = float3(0.0);
    float firstAsh = end;

    for (int i = 0; i < 86 && t < end && trans > 0.012; ++i) {
        bool inS = t >= s.x && t < s.y;
        bool inU = t >= u.x && t < u.y;
        bool inA = t >= a.x && t < a.y;
        float boundary = min(t < s.x ? s.x : (inS ? s.y : end),
                         min(t < u.x ? u.x : (inU ? u.y : end), t < a.x ? a.x : (inA ? a.y : end)));
        if (!inS && !inU && !inA) {
            t = boundary;
            continue;
        }
        float step = min(boundary - t, min(inS ? strideS : 1e9, min(inU ? strideU : 1e9, inA ? strideA : 1e9)));
        float sampleT = t + step * 0.5;
        t = min(t + max(step, 0.01), boundary);
        float3 p = eye + dir * sampleT;
        float3 stem = p - v.vent.xyz;
        float h = saturate(stem.y / columnH);
        stem.xz -= ventSpine(v, h);
        float radius = max(ventStemRadius(v, h), 1.0);
        float r2 = dot(stem.xz, stem.xz) / (radius * radius);
        float3 umbrella = p - v.umbrella.xyz;
        float3 cloud = p - v.cloud.xyz;
        float3 qu = inU ? ashSpace(umbrella, v.umbrella.w, v.optics.x, capFlow) : float3(0.0);
        float3 qa = inA ? ashSpace(cloud, v.cloud.w, v.optics.z, v.bend.zw) : float3(0.0);
        float3 qb = (inS && blastR > 0.0) ? ashSpace(p - blastCenter, blastR, blastH, float2(0.0)) : float3(0.0);
        float pb = (inS && blastR > 0.0) ? 1.0 - dot(qb, qb) : -1.0;
        float ps = (inS && v.column.x > 0.0 && stem.y <= columnH) ? 1.0 - r2 : -1.0;
        float pu = inU ? 1.0 - dot(qu, qu) : -1.0;
        float pa = inA ? 1.0 - dot(qa, qa) : -1.0;
        if (max(max(ps, pb), max(pu, pa)) < -0.31) continue;

        // A single advected noise field runs from the jet through the neck into
        // lateral umbrella outflow. It perturbs the whole silhouette in billows.
        float useOutflow = inU ? smoothstep(-0.14, 0.55, pu) * smoothstep(0.48, 0.88, h) : 0.0;
        float transported = smoothstep(-0.12, 0.5, pa - max(pu, ps)) * smoothstep(-0.18, 0.25, pa);
        float lower = inS ? (1.0 - smoothstep(0.04, 0.19, h)) * (1.0 - transported)
                           * (1.0 - smoothstep(2200.0, 6600.0, sampleT)) : 0.0;
        float3 q = (p - origin) * lerp(rcp(scale), rcp(jetScale), lower);
        // Turning the flow coordinates toward the umbrella radius gives outflow
        // without stretching the texture further every second the game stays open.
        q.y = lerp(q.y, q.y * 0.48 + length(umbrella.xz) * (0.75 / scale), useOutflow);
        q -= float3(0.022 * v.bend.z, 0.073, 0.022 * v.bend.w) * tNow;
        float3 shape = shapesTex.SampleLevel(q, 0.0).rgb;
        float detail = detailsTex.SampleLevel(q * 1.85 + float3(0.39, 0.31, 0.62), 0.0).r;
        float perturb = clamp((shape.r - 0.43) * 1.15 + (detail - 0.42) * 0.29, -0.32, 0.31);
        float body = 0.54 + 1.04 * shape.g;
        float stemFade = smoothstep(0.0, baseFade, stem.y - v.blast.z + 0.20 * v.vent.w)
                       * (1.0 - smoothstep(0.84, 1.0, h));
        float stemSigma = inS ? roughDensity(ps, perturb) * stemFade * (v.column.y * 0.75 / radius) : 0.0;
        float blastSigma = roughDensity(pb, perturb) * v.blast.y * (2.8 / blastH);
        float umbrellaSigma = inU ? roughDensity(pu, perturb) * (0.75 * v.optics.y / v.optics.x) : 0.0;
        float cloudSigma = inA ? roughDensity(pa, perturb * 0.74) * (0.75 * v.optics.w / v.optics.z) : 0.0;
        float nearSigma = stemSigma + blastSigma;
        float attached = max(nearSigma, umbrellaSigma) + min(nearSigma, umbrellaSigma) * 0.46;
        float sigma = (v.blast.w > 0.5 ? max(attached, cloudSigma) : attached + cloudSigma) * body;
        if (sigma * step < 0.0008) continue;

        float ws = nearSigma / max(nearSigma + umbrellaSigma + cloudSigma, 1e-7);
        float wu = umbrellaSigma / max(nearSigma + umbrellaSigma + cloudSigma, 1e-7);
        float wa = 1.0 - ws - wu;
        float stemSlope = 0.11 + 0.34 * smoothstep(0.35, 0.83, h);
        float3 normalS = normalize(float3(stem.x, -stemSlope * radius, stem.z));
        float3 normalU = inU ? ashNormal(umbrella, v.umbrella.w, v.optics.x) : float3(0.0);
        float3 normalA = inA ? ashNormal(cloud, v.cloud.w, v.optics.z) : float3(0.0);
        float3 normal = ws * normalS + wu * normalU + wa * normalA;
        float edgeLight = 1.0 - abs(dot(normal, dir)) * 0.55;
        float3 lowerAsh = float3(0.18, 0.142, 0.115);
        float3 paleAsh = float3(0.39, 0.324, 0.266);
        float upper = 0.45 * smoothstep(0.36, 0.87, h) + 0.20 * wa;
        float3 albedo = lerp(lowerAsh, paleAsh, saturate(0.24 + upper + (shape.b - 0.5) * 0.9));
        float3 lighting = sky * (0.46 + 0.36 * edgeLight) + uSky.skySideAndTime.rgb * (0.22 + 0.28 * edgeLight);
        if (sunOn) {
            float hM = p.y + horizonDropFrom(p.xz, eye.xz, sphere) + uVolc.sky.steerDatum.z - uSky.skyAmbientAndSea.w;
            float3 beam = cloudSunAtAltitude(sun.y, hM, sunColor, sphere, uSky.sunDirAndEclipse.w);
            float ahead = shapesTex.SampleLevel(q + sun * 0.055, 0.0).r;
            float lobe = saturate(0.55 + 1.85 * (shape.r - ahead));
            float sunSide = saturate(dot(normal, sun) * 0.68 + 0.37);
            float reach = rcp(1.0 + sigma * scale * 0.55);
            lighting += beam * (sunSide * phase * lobe * (1.1 + 2.5 * reach) + 0.08);
        }

        // The agitated incandescent core is confined to the vent and the lowest
        // part of the rising jet. The upper ash only scatters actual light.
        float3 glowing = float3(0.0);
        if (stemSigma > 0.0 && ventLight > 0.001 && stem.y < heatHeight * 3.0) {
            float hot = exp(-max(stem.y, 0.0) / max(heatHeight * 0.55, 1.0));
            hot *= 1.0 - smoothstep(heatHeight * 1.9, heatHeight * 3.0, stem.y);
            float core = exp(-r2 * 4.7);
            float fountains = smoothstep(0.31, 0.69, shape.g * 0.6 + detail * 0.4);
            glowing = ventColor * (hot * min(ventLight, 7.0) * (core * (0.25 + fountains * 0.75) + 0.075) * ws);
        }
        if (blastSigma > 0.0) {
            float pulse = exp(-dot(qb, qb) * 3.5) * v.blast.y;
            glowing += ventColor * (min(ventLight, 9.0) * pulse * ws);
        }
        if (uVolc.flash.w > 0.001) {
            float3 bolt = p - uVolc.flash.xyz;
            glowing += float3(0.76, 0.82, 1.26) * (uVolc.flash.w / (1.0 + dot(bolt, bolt) / 2.6e6));
        }
        float solidFade = smoothstep(0.0, min(radius * 0.25, 28.0), sceneDist - sampleT);
        float collided = 1.0 - exp(-sigma * step * solidFade);
        scattered += trans * collided * (albedo * lighting * INV_PI + glowing);
        trans *= 1.0 - collided;
        firstAsh = min(firstAsh, sampleT);
    }
    if (trans >= 0.999) return Clear;

    float altitude = max(0.0, eye.y + dir.y * firstAsh + uVolc.sky.steerDatum.z - uSky.skyAmbientAndSea.w);
    float haze = 1.0 - exp(-firstAsh * (0.000007 + uSky.airHaze.x * 0.2) * exp(-altitude / 16000.0));
    float3 hazed = lerp(scattered, evalSkyRadiance(uSky, dir) * (1.0 - trans), haze * 0.65);
    if (uVolc.eyeAndClouds.w > 0.5) {
        // The compose pass already has all the weather clouds under this pass.
        // Restore the foreground share so only the clouds behind ash are dimmed.
        float4 rendered = cloudsTex.SampleLevel(input.uv, 0.0);
        if (rendered.a < 0.999) {
            float foreground = cloudTransBefore(eye, dir, firstAsh, sceneDist, rendered.a, sphere, uSky.volcano);
            foreground = max(foreground, rendered.a);
            float frontShare = saturate((1.0 - foreground) / max(1.0 - rendered.a, 0.001));
            hazed = hazed * foreground + rendered.rgb * (frontShare * (1.0 - trans));
        }
    }
    return float4(hazed, saturate(trans));
}
