[[vk::binding(0, 2)]] Sampler2DShadow firstBoundary : register(t0, space2) : register(s0, space2);
[[vk::binding(0, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b0, space3);

[shader("fragment")]
void fragmentMain(float4 position : SV_Position) {
    // Re-rasterize the same two-sided S01 boundary. Strictly peel the nearest stored
    // depth, then reversed D32 selects the next crossing, also for an eye in matter.
    if (firstBoundary.SampleCmpLevelZero(position.xy * inverseTargetSize.xy, position.z) >= 0.5) {
        discard;
    }
}
