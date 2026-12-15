#include "voxel-render/VoxelDisplay.slang"

[[vk::binding(0, 2)]] Sampler2D coverageSamples : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D background : register(t1, space2) : register(s1, space2);
[[vk::binding(0, 3)]] ConstantBuffer<float4> offsetAndInverseSize : register(b0, space3);

[shader("fragment")]
float4 fragmentMain(float4 pixel : SV_Position) : SV_Target {
    const float2 origin = floor(pixel.xy) * 4 + offsetAndInverseSize.xy;
    const float2 inverseSize = offsetAndInverseSize.zw;
    float4 sum = float4(0,0,0,0);
    [unroll]
    for (uint row = 0; row < 4; ++row) {
        [unroll]
        for (uint column = 0; column < 4; ++column) {
            const float2 center = origin + float2(column, row) + 0.5;
            sum += coverageSamples.SampleLevel(center * inverseSize, 0);
        }
    }
    // The background is the actual same-frame UNORM target before opaque terrain.
    const float3 encoded = background.SampleLevel((origin + 2.0) * inverseSize, 0).rgb;
    const float3 sky = select(encoded <= 0.04045, encoded / 12.92, pow((encoded + 0.055) / 1.055, 2.4));
    return encodeVoxelDisplay((sum.rgb + (16 - sum.a) * sky) / 16);
}
