struct WorldVertexUniforms {
    float4x4 viewProjectionMatrix;
};

[[vk::binding(0, 1)]] ConstantBuffer<WorldVertexUniforms> worldVertexUniforms : register(b0, space1);

struct VertexInput {
    [[vk::location(0)]] float3 positionMeters : TEXCOORD0;
    [[vk::location(1)]] float3 normalDirection : TEXCOORD1;
    [[vk::location(2)]] float temperatureKelvin : TEXCOORD2;
    [[vk::location(3)]] float elevationOffsetMeters : TEXCOORD3;
    [[vk::location(4)]] float flowSpeedMetersPerSecond : TEXCOORD4;
    [[vk::location(5)]] float ambientOcclusionFactor : TEXCOORD5;
    [[vk::location(6)]] float2 cellCoordinate : TEXCOORD6;
};

struct VertexOutput {
    float4 clipPosition : SV_Position;
    float3 normalDirection : TEXCOORD0;
    float temperatureKelvin : TEXCOORD1;
    float elevationOffsetMeters : TEXCOORD2;
    float flowSpeedMetersPerSecond : TEXCOORD3;
    float ambientOcclusionFactor : TEXCOORD4;
    float2 cellCoordinate : TEXCOORD5;
};

[shader("vertex")]
VertexOutput vsMain(VertexInput input) {
    VertexOutput output;
    output.clipPosition = mul(worldVertexUniforms.viewProjectionMatrix, float4(input.positionMeters, 1.0));
    output.normalDirection = input.normalDirection;
    output.temperatureKelvin = input.temperatureKelvin;
    output.elevationOffsetMeters = input.elevationOffsetMeters;
    output.flowSpeedMetersPerSecond = input.flowSpeedMetersPerSecond;
    output.ambientOcclusionFactor = input.ambientOcclusionFactor;
    output.cellCoordinate = input.cellCoordinate;
    return output;
}
