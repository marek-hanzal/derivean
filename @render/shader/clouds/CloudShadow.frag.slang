// 1:1 port of @game/src/clouds/service/CloudShadow.ts: projects 3 WMO bands along sun slant into R8_UNORM ground shadow map.
import CloudDensity;

struct CloudShadowGenUniforms {
    CloudSky sky;
    float4 place;         // xy = centreXZ (render space), z = span m, w = ground plane Y (render space)
    float4 sunDir;        // xyz = unit vector toward Sun, w = unused
    float4 tornadoVortex; // xz = vortex render pos, y = phase time, w = signed intensity
};

[[vk::binding(0, 3)]] ConstantBuffer<CloudShadowGenUniforms> uGen : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2DArray bandsTex : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler3D shapesTex : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler3D detailsTex : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D levelsTex : register(t3, space2) : register(s3, space2);

struct FSIn {
    float2 uv : TEXCOORD0;
};

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    float3 sun = uGen.sunDir.xyz;
    // Match SkyLight::discGate extinction (-0.016) so cloud shadows never flash off while direct sunset light is still active.
    if (sun.y <= -0.02) return float4(1.0, 0.0, 0.0, 1.0);

    float slant = 1.0 / max(sun.y, 0.12);
    float3 foot = float3(
        uGen.place.x + (input.uv.x - 0.5) * uGen.place.z,
        uGen.place.w,
        uGen.place.y + (input.uv.y - 0.5) * uGen.place.z);

    CloudSky c = uGen.sky;
    float isFarMap = (uGen.place.z > 40000.0) ? 1.0 : 0.0;
    float depth = 0.0;

    for (int band = 0; band < 3; ++band) {
        float4 range = cloudRange(c, band);
        if (range.z <= 0.0) continue;
        float3 middleRaw = foot + sun * ((0.5 * (range.x + range.y) - c.steerDatum.z - foot.y) * slant);
        float3 middle = deformWallCloud(middleRaw, uGen.tornadoVortex, band).xyz;
        float4 shape = sampleBands(bandsTex, cloudCell(c, middle), band * 2, c.grid.w);
        if (shape.x < 0.01) continue;

        float bandSize = smallRepeat(band);
        float2 bandWind = cloudWind(c, band);
        float4 bandDrift = cloudDrift(c, band);
        float thick = max(shape.z - shape.y, 1.0);
        for (int i = 0; i < 5; ++i) {
            float height = lerp(shape.y, shape.z, (float(i) + 0.5) / 5.0) - c.steerDatum.z;
            float3 pRaw = foot + sun * ((height - foot.y) * slant);
            float3 p = deformWallCloud(pRaw, uGen.tornadoVortex, band).xyz;
            float ext = max(bandCloudOf(c, bandsTex, shapesTex, detailsTex, levelsTex,
                                        band, range, bandSize, bandWind, bandDrift,
                                        p, cloudCell(c, p), 0.0, 0.0, isFarMap).x, 0.0);
            depth += ext * (thick / 5.0) * slant;
        }
    }

    // LeastThrough = 0.03, ForwardShare = 0.14, ForwardThinning = 0.42, ShadowDepthGain = 1.35
    float tau = depth * 1.35;
    float trans = 0.03 + 0.97 * lerp(exp(-tau), exp(-tau * 0.42), 0.14);
    return float4(saturate(trans), 0.0, 0.0, 1.0);
}
