module Volcano;

public struct VolcanoGpu {
    public float4 vent;
    public float4 column;
    public float4 bend;
    public float4 umbrella;
    public float4 cloud;
    public float4 optics;
    public float4 blast;
};

public float2 ventSpine(VolcanoGpu v, float h) {
    return v.bend.xy * (h * (0.4 + 0.6 * h));
}

public float ventStemRadius(VolcanoGpu v, float h) {
    return v.vent.w * (0.78 + 0.90 * h) + v.column.x * (0.062 * h + 0.050 * h * h)
           + v.umbrella.w * (0.15 * smoothstep(0.38, 0.80, h));
}

public float2 umbrellaFlow(VolcanoGpu v) {
    float tilt = length(v.bend.xy) / max(v.column.x, 1.0);
    return v.bend.zw * smoothstep(0.15, 0.42, tilt);
}

// Stretch the advected cloud downwind at constant horizontal area.
public float3 ashSpace(float3 p, float radius, float halfHeight, float2 flow) {
    float weightSq = dot(flow, flow);
    float2 along = flow * (dot(p.xz, flow) / max(weightSq, 0.000001));
    float stretch = 1.0 + 0.4 * sqrt(weightSq);
    float2 q = ((p.xz - along) * stretch + along / stretch) / radius;
    return float3(q.x, p.y / halfHeight, q.y);
}

// Integral of max(1 - |x|², 0) through a compact ellipsoid, clipped to t >= 0.
// The center vertical chord has optical depth tau, so terrain, water and cloudy
// air share the shadow of the same ash that is visible in VolcanoPlume.
float ashRayTau(float3 p, float3 dir, float4 body, float halfHeight, float tau, float2 flow) {
    if (tau <= 0.001 || body.w <= 0.0 || p.y > body.y + halfHeight) return 0.0;
    float3 o = ashSpace(p - body.xyz, body.w, halfHeight, flow);
    float3 d = ashSpace(dir, body.w, halfHeight, flow);
    float a = dot(d, d);
    float h = -dot(o, d) / a;
    float3 closest = o + h * d;
    float depth = 1.0 - dot(closest, closest);
    if (depth <= 0.0) return 0.0;
    float edge = sqrt(depth / a);
    float begin = max(-edge, -h);
    if (begin >= edge) return 0.0;
    float x = begin / edge;
    return tau * (0.75 * depth * edge / halfHeight) * (0.6666667 - x * (1.0 - x * x / 3.0));
}

public float volcanicSunTrans(VolcanoGpu v, float3 p, float3 towardSun) {
    if (max(v.optics.y, v.optics.w) <= 0.001 || towardSun.y <= 0.001) return 1.0;
    float attached = ashRayTau(p, towardSun, v.umbrella, v.optics.x, v.optics.y, umbrellaFlow(v));
    float transported = ashRayTau(p, towardSun, v.cloud, v.optics.z, v.optics.w, v.bend.zw);
    float tau = v.blast.w > 0.5 ? max(attached, transported) : attached + transported;
    return tau > 0.0 ? exp(-min(tau, 16.0)) : 1.0;
}

// Physical Wien/Planck blackbody radiance for incandescent silicate melt (NIST SP 250-43).
// Preserves exact physical R:G:B temperature ratios without channel clamping:
// 900 K = deep cherry red, 1200 K = rich lava crimson-orange, 1450 K = fiery orange-gold, 1700 K = bright golden core.
public float3 lavaBlackbody(float kelvin) {
    float T = clamp(kelvin, 720.0, 2000.0);
    // Exact Wien spectral radiance ratio across 625 / 550 / 470 nm (matching LavaLight.cpp),
    // normalized so red (625 nm) == 1.0 at 1360 K. Prefactors are exact (625/lambda)^5 ratios.
    const float c2 = 1.4387769e7;
    const float invRef = 1.0 / (625.0 * 1360.0);
    float r = exp(c2 * (invRef - 1.0 / (625.0 * T)));
    float g = 1.8946 * exp(c2 * (invRef - 1.0 / (550.0 * T)));
    float b = 4.1656 * exp(c2 * (invRef - 1.0 / (470.0 * T)));
    // Soft luminous rolloff above 5.5 HDR keeps chromaticity intact while preventing flat white clipping under AgX.
    float peak = max(r, max(g, b));
    float scale = peak > 5.5 ? ((5.5 + log2(1.0 + (peak - 5.5) * 0.5)) / peak) : 1.0;
    return float3(r, g, b) * scale;
}

// Unit-peak blackbody chromaticity for cooler plume/vent glows without low-temperature underflow.
public float3 lavaHue(float temperature) {
    float T = clamp(temperature, 600.0, 2200.0);
    const float c2 = 1.4387769e7;
    const float invR = 1.0 / (625.0 * T);
    float3 rel = float3(
        1.0,
        1.8946 * exp(c2 * (invR - 1.0 / (550.0 * T))),
        4.1656 * exp(c2 * (invR - 1.0 / (470.0 * T)))
    );
    return rel / max(rel.r, max(rel.g, rel.b));
}

public float3 volcanicIrradiance(VolcanoGpu v, float3 p, float3 normal) {
    if (v.column.w <= 0.001) return float3(0.0);
    float height = max(3.0, v.vent.w * 1.2);
    float airRadius = max(15.0, v.vent.w * 1.65);
    float3 toSource = v.vent.xyz + float3(0.0, height, 0.0) - p;
    float distanceSq = dot(toSource, toSource);
    float light = v.column.w * (1.0 + 2.0 * v.blast.y) / (distanceSq + airRadius * airRadius);
    if (light < 0.001) return float3(0.0);
    float facing = dot(toSource, normal) * rsqrt(max(distanceSq, 1.0));
    float ndl = dot(normal, normal) > 0.0 ? saturate(facing) : 0.30;
    return lavaHue(v.column.z) * (min(light, 14.0) * smoothstep(0.001, 0.005, light) * ndl);
}

// Rising ash entrains humid ambient air on its edges and displaces the water
// cloud in the hotter core. Keep the deformation within the width of the stem.
public float volcanicCloudResponse(VolcanoGpu v, float3 p) {
    if (v.column.x <= 0.0 || v.column.y <= 0.001) return 1.0;
    float height = p.y - v.vent.y;
    if (height <= v.blast.z || height >= v.column.x) return 1.0;
    float h = height / v.column.x;
    float2 rel = p.xz - v.vent.xz - ventSpine(v, h);
    float radius = max(ventStemRadius(v, h), 1.0);
    float distanceSq = dot(rel, rel) / (radius * radius);
    if (distanceSq >= 5.76) return 1.0;
    float core = 1.0 - smoothstep(0.23, 1.05, distanceSq);
    float edge = smoothstep(0.42, 1.35, distanceSq) * (1.0 - smoothstep(2.4, 5.76, distanceSq));
    float strength = smoothstep(0.0, 0.12, h) * (1.0 - smoothstep(0.84, 1.0, h));
    return 1.0 + strength * (edge * 0.30 - core * 0.84);
}
