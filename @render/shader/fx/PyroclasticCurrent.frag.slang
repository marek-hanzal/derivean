// Terrain-bounded, front-to-back ash. Visual reference: Cole 1997 and Swanson 1980 (docs/credits/volcanism.md).
import Common;
import Atmosphere;
import CloudDensity;
import CloudRay;
import Volcano;

struct CurrentUniforms {
    CloudSky cloudSky;
    float4 eyeAndClouds;
    float4 forwardAndTime;
    float4 originAndCell;
    float4 sizeAndReach; // xy = atlas dimensions, z = absolute altitude offset, w = maximum distance
    float4 grainAndFlow; // xy = stable horizontal grain origin, zw = horizontal flow
    float4 bounds;       // xy = curved vertical bounds, z = coarse atlas needs native footprints
};

[[vk::binding(0, 3)]] ConstantBuffer<CurrentUniforms> uCurrent : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<SkyUniforms> uSky : register(b1, space3);
[[vk::binding(0, 2)]] Sampler2DArray flowTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D shapesTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D halfDepthTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D cloudsTex : register(t3, space2) : register(s3, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

static const float4 Clear = float4(0.0, 0.0, 0.0, 1.0);

float2 raySlab(float origin, float velocity, float lo, float hi) {
    if (abs(velocity) <= 1e-7) return origin >= lo && origin <= hi ? float2(-1e9, 1e9) : float2(1e9, -1e9);
    float2 t = (float2(lo, hi) - origin) / velocity;
    return float2(min(t.x, t.y), max(t.x, t.y));
}

float4 currentAt(int2 cell, int2 size, int layer = 0) {
    if (any(cell < 0) || any(cell >= size)) return float4(0.0);
    return flowTex.SampleLevel(float3((float2(cell) + 0.5) / float2(size), float(layer)), 0.0);
}

float nearestLip(float2 f, float4 open, float roll) {
    float4 edge = lerp(float4(1.0), float4(f.x, f.y, 1.0 - f.x, 1.0 - f.y), open);
    float2 axis = min(edge.xy, edge.zw);
    float corner = max(0.0, roll - abs(axis.x - axis.y));
    return min(axis.x, axis.y) - corner * corner / (4.0 * roll);
}

// The weather pass has already composed its whole column. Only restore the
// foreground cloud colour, estimated here from the intersected layer lengths.
float4 restoreCloud(float4 ash, float2 uv, float firstAsh, float scene, float eyeAlt, float dirY, float radius) {
    if (uCurrent.eyeAndClouds.w < 0.5) return ash;
    float4 cloud = cloudsTex.SampleLevel(uv, 0.0);
    if (cloud.a >= 0.999) return ash;
    float front = 0.0;
    float full = 0.0;
    for (int band = 0; band < 3; ++band) {
        float4 range = cloudRange(uCurrent.cloudSky, band);
        if (range.z <= 0.0) continue;
        float2 section = cloudRayInterval(eyeAlt, dirY, range.xy, radius, min(scene, 192000.0));
        float inverseThickness = rcp(max(range.y - range.x, 30.0));
        full += max(0.0, section.y - section.x) * inverseThickness;
        front += max(0.0, min(section.y, firstAsh) - section.x) * inverseThickness;
    }
    float foreground = exp(log(max(0.00001, cloud.a)) * saturate(front / max(full, 0.0001)));
    float share = saturate((1.0 - foreground) / (1.0 - cloud.a));
    ash.rgb = ash.rgb * foreground + cloud.rgb * (share * (1.0 - ash.a));
    return ash;
}

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float3 eye = uCurrent.eyeAndClouds.xyz;
    float3 dir = normalize(input.ray);
    float3 origin = uCurrent.originAndCell.xyz;
    float spacing = uCurrent.originAndCell.w;
    int2 size = int2(uCurrent.sizeAndReach.xy);
    float radius = uSky.skyGlowAndRadius.w;
    float2 maxXZ = origin.xz + float2(size) * spacing;

    float2 xHit = raySlab(eye.x, dir.x, origin.x, maxXZ.x);
    float2 zHit = raySlab(eye.z, dir.z, origin.z, maxXZ.y);
    float2 yHit = raySlab(eye.y, dir.y, uCurrent.bounds.x, uCurrent.bounds.y);
    float enter = max(max(max(xHit.x, yHit.x), zHit.x), 0.5);
    float leave = min(min(min(xHit.y, yHit.y), zHit.y), uCurrent.sizeAndReach.w);
    if (enter >= leave) return Clear;

    float cosFwd = max(dot(dir, uCurrent.forwardAndTime.xyz), 0.08);
    float scene = halfDepthTex.SampleLevel(input.uv, 0.0).r / cosFwd;
    leave = min(scene, leave);
    if (enter >= leave) return Clear;

    float2 o = (eye.xz - origin.xz) / spacing;
    float2 d = dir.xz / spacing;
    int2 tile = clamp(int2(floor(o + (enter + 0.001) * d)), int2(0), size - 1);
    int2 tileStep = int2(d.x >= 0.0 ? 1 : -1, d.y >= 0.0 ? 1 : -1);
    float2 edge = float2(tile) + float2(tileStep.x > 0 ? 1.0 : 0.0, tileStep.y > 0 ? 1.0 : 0.0);
    float2 hit = float2(abs(d.x) > 1e-9 ? (edge.x - o.x) / d.x : 1e9,
                        abs(d.y) > 1e-9 ? (edge.y - o.y) / d.y : 1e9);
    float2 hop = rcp(max(abs(d), 1e-9));

    float through = 1.0;
    float3 integrated = float3(0.0);
    float firstAsh = leave;
    float3 sun = uSky.sunDirAndEclipse.xyz;
    float3 sunLight = uSky.sunLightAndExp.rgb;
    float3 skyLight = 0.68 * uSky.skyAmbientAndSea.rgb + 0.31 * uSky.skySideAndTime.rgb;
    float2 advection = uCurrent.grainAndFlow.zw;
    float offsetTime = uCurrent.forwardAndTime.w;
    float ab = uCurrent.sizeAndReach.z;

    // Walk only the occupied terrain tiles crossed by this ray. Vertical slabs
    // retain thin ash near the ground, even viewed at shallow incidence.
    for (int visit = 0; visit < 321 && leave > enter && through > 0.014; ++visit) {
        float nextBoundary = max(enter, min(hit.x, hit.y));
        float tileLeave = min(leave, nextBoundary);
        float4 flow = currentAt(tile, size);
        if (flow.z > 0.001 && tileLeave > enter) {
            float2 cellCenter = origin.xz + (float2(tile) + 0.5) * spacing;
            float3 footprint = uCurrent.bounds.z > 0.5 ? currentAt(tile, size, 1).xyz : float3(0.0);
            float2 nativeCentre = cellCenter + footprint.xy;
            float drop = horizonDropFrom(cellCenter, eye.xz, radius);
            float floor = origin.y + flow.x - drop;
            float4 west = currentAt(tile + int2(-1, 0), size);
            float4 south = currentAt(tile + int2(0, -1), size);
            float4 east = currentAt(tile + int2(1, 0), size);
            float4 north = currentAt(tile + int2(0, 1), size);
            float4 neighborTau = float4(west.z, south.z, east.z, north.z);
            float4 supported = step(0.001, neighborTau);
            float2 gradient = (supported.zw * (float2(east.x, north.x) - flow.x)
                             + supported.xy * (flow.x - float2(west.x, south.x)))
                            / (spacing * max(supported.zw + supported.xy, 1.0));
            float relativeEyeY = eye.y - (floor + dot(gradient, eye.xz - cellCenter));
            float relativeUp = dir.y - dot(gradient, dir.xz);
            float2 h = raySlab(relativeEyeY, relativeUp, 0.0, flow.y * 1.35);
            float first = max(enter, h.x);
            float last = min(tileLeave, h.y);
            if (footprint.z > 0.0) {
                float2 xClip = raySlab(eye.x, dir.x, nativeCentre.x - footprint.z, nativeCentre.x + footprint.z);
                float2 zClip = raySlab(eye.z, dir.z, nativeCentre.y - footprint.z, nativeCentre.y + footprint.z);
                first = max(first, max(xClip.x, zClip.x));
                last = min(last, min(xClip.y, zClip.y));
            }
            if (last > first) {
                float4 open = 1.0 - smoothstep(0.001, 0.036, neighborTau);
                if (footprint.z > 0.0) open = float4(1.0);
                int steps = int(clamp(ceil((last - first) / max(2.0, 0.17 * spacing)), 2.0, 8.0));
                float stride = (last - first) / float(steps);
                float3 toward = normalize(float3(advection.x, 3.0, advection.y));
                float warm = smoothstep(820.0, 1180.0, flow.w);
                float roll = lerp(0.48, 0.14, smoothstep(0.02, 2.0, flow.z));
                float feather = 0.10 * max(max(open.x, open.y), max(open.z, open.w));
                float4 tauChange = (neighborTau - flow.z) * (1.0 - open);
                for (int i = 0; i < steps && through > 0.014; ++i) {
                    float t = first + (float(i) + 0.5) * stride;
                    float3 p = eye + dir * t;
                    float2 foot = saturate(o + t * d - float2(tile));
                    if (footprint.z > 0.0) foot = saturate((p.xz - nativeCentre) / (2.0 * footprint.z) + 0.5);
                    float altitude = relativeEyeY + relativeUp * t;
                    float2 uvNoise = (p.xz + uCurrent.grainAndFlow.xy) / 185.0;
                    uvNoise -= advection * (offsetTime / 185.0);
                    float3 q = float3(uvNoise.x, altitude / max(32.0, 2.2 * flow.y), uvNoise.y);
                    float2 swirl = shapesTex.SampleLevel(q + float3(0.17, 0.21, 0.41), 0.0).rg;
                    float lip = nearestLip(foot, open, roll) - feather * swirl.y;
                    float crest = smoothstep(0.18, 0.74, swirl.x);
                    float cap = flow.y * (0.47 + 0.88 * crest) * smoothstep(0.0, 0.32, lip);
                    float f = altitude / max(cap, 0.02);
                    float body = (1.0 - smoothstep(0.36, 1.0, f)) * smoothstep(0.0, 0.20, lip);
                    if (body <= 0.0005) continue;
                    float4 blend = max(0.0, float4(0.5 - foot, foot - 0.5));
                    float tau = max(0.0, flow.z + dot(tauChange, blend));
                    float sigma = body * tau * (1.7 / max(cap, 0.02)) * (0.59 + 0.70 * swirl.y);
                    float fade = smoothstep(0.0, 2.0, scene - t);
                    float opacity = 1.0 - exp(-sigma * stride * fade);
                    float relief = saturate(swirl.x * (0.55 + 0.55 * f));
                    float3 dusty = lerp(float3(0.112, 0.096, 0.089), float3(0.36, 0.313, 0.260), relief);
                    float sunSide = 0.27 + 0.73 * saturate(dot(sun, toward) + f * 0.56);
                    float3 uncurved = p + float3(0.0, drop, 0.0);
                    float daylight = volcanicSunTrans(uSky.volcano, uncurved, sun) * sunSide;
                    float3 light = (skyLight + sunLight * daylight) * dusty * INV_PI;
                    light += volcanicIrradiance(uSky.volcano, uncurved, float3(0.0)) * 0.4;
                    light += lavaHue(flow.w) * warm * (0.13 + 0.42 * swirl.y) * (1.0 - saturate(f));
                    integrated += through * opacity * light;
                    through *= 1.0 - opacity;
                    firstAsh = min(firstAsh, t);
                }
            }
        }
        bool x = hit.x <= hit.y + 1e-5;
        bool z = hit.y <= hit.x + 1e-5;
        if (x) { tile.x += tileStep.x; hit.x += hop.x; }
        if (z) { tile.y += tileStep.y; hit.y += hop.y; }
        enter = nextBoundary;
        if (any(tile < 0) || any(tile >= size)) break;
    }

    if (through >= 0.999) return Clear;
    float haze = 1.0 - exp(-firstAsh * (0.000009 + uSky.airHaze.x * 0.24));
    float3 colour = lerp(integrated, evalSkyRadiance(uSky, dir) * (1.0 - through), haze * 0.68);
    return restoreCloud(float4(colour, through), input.uv, firstAsh, scene, eye.y + ab, dir.y, radius);
}
