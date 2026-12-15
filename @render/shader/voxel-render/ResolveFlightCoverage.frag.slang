#include "voxel-render/VoxelDisplay.slang"

[[vk::binding(0, 2)]] Sampler2D coverageSamples : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D background : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D nativeColor : register(t2, space2) : register(s2, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b1, space3);
[[vk::binding(0, 3)]] ConstantBuffer<float4> offsetAndInverseSize : register(b0, space3);

[shader("fragment")]
float4 fragmentMain(float4 pixel : SV_Position) : SV_Target {
    const float2 origin = floor(pixel.xy) * 4 + offsetAndInverseSize.xy;
    const float2 inverseSize = offsetAndInverseSize.zw;
    const float4 wall = inverseTargetSize.x > 0 ? nativeColor.SampleLevel(pixel.xy * inverseTargetSize.xy, 0) : 0;
    float4 sum = float4(0,0,0,0);
    [unroll]
    for (uint row = 0; row < 4; ++row) {
        [unroll]
        for (uint column = 0; column < 4; ++column) {
            const float2 center = origin + float2(column, row) + 0.5;
            const float4 surface = coverageSamples.SampleLevel(center * inverseSize, 0);
            if (wall.a == 0 || surface.a > 0) {
                sum += float4(surface.rgb, abs(surface.a));
            }
        }
    }
    if (wall.a != 0 && sum.a == 0) {
        return wall;
    }
    // Both the winning wall and the original sky are same-frame UNORM colors.
    const float3 encoded = wall.a != 0 ? wall.rgb : background.SampleLevel((origin + 2.0) * inverseSize, 0).rgb;
    const float3 base = select(encoded <= 0.04045, encoded / 12.92, pow((encoded + 0.055) / 1.055, 2.4));
    return encodeVoxelDisplay((sum.rgb + (16 - sum.a) * base) / 16);
}
