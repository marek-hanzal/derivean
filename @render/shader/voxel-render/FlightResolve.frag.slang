[[vk::binding(0, 2)]] Sampler2D nativeColor : register(t0, space2) : register(s0, space2);
[[vk::binding(0, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b0, space3);

[shader("fragment")]
float4 fragmentMain(float4 pixel : SV_Position) : SV_Target {
    const float4 color = nativeColor.SampleLevel(pixel.xy * inverseTargetSize.xy, 0);
    if (color.a == 0) {
        discard;
    }
    return color;
}
