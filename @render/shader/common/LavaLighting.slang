module LavaLighting;

import Atmosphere;

public float3 lavaIrradiance(SkyUniforms sky, float3 point, float3 normal) {
    if (sky.lavaLightMeta.x <= 0.0 || dot(point, point) >= sky.lavaLightMeta.z) return float3(0.0);
    float3 light = float3(0.0);
    for (int i = 0; i < min(int(sky.lavaLightMeta.x), 8); ++i) {
        float4 patch = sky.lavaLightPosition[i];
        float3 delta = patch.xyz - point;
        float distanceSq = dot(delta, delta);
        float radiusSq = patch.w * patch.w;
        if (distanceSq >= 36.0 * radiusSq) continue;
        float solidAngle = radiusSq / (radiusSq + distanceSq);
        float incidence = saturate(dot(delta, normal) * rsqrt(max(distanceSq, 0.01)));
        // Rough, broken banks and low lava fronts reflect a little sideways light onto near tops.
        float facing = max(incidence, 0.19 * solidAngle * saturate(normal.y));
        float fade = 1.0 - smoothstep(20.0, 36.0, distanceSq / radiusSq);
        light += sky.lavaLightRadiance[i].rgb * (solidAngle * facing * fade);
    }
    return min(light, float3(10.0));
}
